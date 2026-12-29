///|/ Copyright (c) Prusa Research 2022 - 2023 Oleksandra Iushchenko @YuSanka, David Kocík @kocikdav, Vojtěch Bubník @bubnikv, Enrico Turri @enricoturri1966, Lukáš Matěna @lukasmatena
///|/ Copyright (c) 2022 KARBOWSKI Piotr
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "AppUpdater.hpp"

#include <atomic>
#include <functional>
#include <sstream>
#include <string>
#include <thread>

#include <boost/log/trivial.hpp>
#include <boost/property_tree/json_parser.hpp>

#include "slic3r/GUI/format.hpp"
#include "slic3r/GUI/GUI.hpp"
#include "slic3r/GUI/GUI_App.hpp"
#include "slic3r/GUI/I18N.hpp"
#include "slic3r/Utils/Http.hpp"

#include "libslic3r/libslic3r.h"
#include "libslic3r/ProjectRelease.hpp"

namespace Slic3r {

wxDEFINE_EVENT(EVT_SLIC3R_VERSION_ONLINE, wxCommandEvent);
wxDEFINE_EVENT(EVT_SLIC3R_APP_DOWNLOAD_FAILED, wxCommandEvent);

// priv handles manual version check in a separate thread
struct AppUpdater::priv {
	priv() = default;

	bool http_get_file(const std::string& url
		, size_t size_limit
		, std::function<bool(Http::Progress)> progress_fn
		, std::function<bool(std::string /*body*/, std::string& error_message)> completefn
		, std::string& error_message
	) const;

	void version_check(const std::string& version_check_url);

	std::thread      m_thread;
	std::atomic_bool m_cancel { false };
	std::atomic_bool m_triggered_by_user { false };
	bool             get_triggered_by_user() const { return m_triggered_by_user; }
};

bool AppUpdater::priv::http_get_file(
	const std::string& url,
	size_t size_limit,
	std::function<bool(Http::Progress)> progress_fn,
	std::function<bool(std::string /*body*/, std::string& error_message)> complete_fn,
	std::string& error_message) const
{
	bool res = false;
	Http::get(url)
		.size_limit(size_limit)
		.on_progress([&, progress_fn](Http::Progress progress, bool& cancel) {
			cancel = (m_cancel ? true : !progress_fn(std::move(progress)));
			if (cancel)
				BOOST_LOG_TRIVIAL(debug) << "AppUpdater::priv::http_get_file canceled";
		})
		.on_error([&](std::string /*body*/, std::string error, unsigned http_status) {
			error_message = GUI::format("Error getting: `%1%`: HTTP %2%, %3%",
				url,
				http_status,
				error);
			BOOST_LOG_TRIVIAL(error) << error_message;
		})
		.on_complete([&](std::string body, unsigned /* http_status */) {
			assert(complete_fn != nullptr);
			res = complete_fn(body, error_message);
		})
		.perform_sync();

	return res;
}

void AppUpdater::priv::version_check(const std::string& version_check_url)
{
	assert(!version_check_url.empty());
	std::string error_message;
	bool res = http_get_file(version_check_url, 1024 * 1024
		, [](Http::Progress) { return true; }
		, [&](std::string body, std::string& error_message) {
			try {
				boost::property_tree::ptree release;
				std::istringstream input(body);
				boost::property_tree::read_json(input, release);
				const std::string tag = release.get<std::string>("tag_name");
				const auto version = ProjectRelease::parse_version(tag);
				if (release.get<bool>("draft") || release.get<bool>("prerelease") || !version) {
					error_message = "Invalid stable project release.";
					return false;
				}
				const auto &v = *version;
				const auto number = GUI::format("%1%.%2%.%3%.%4%", v[0], v[1], v[2], v[3]);
				if (wxApp::GetInstance() != nullptr && !m_cancel) {
					auto *event = new wxCommandEvent(EVT_SLIC3R_VERSION_ONLINE);
					event->SetString(GUI::from_u8(number));
					GUI::wxGetApp().QueueEvent(event);
				}
				return true;
			} catch (const boost::property_tree::ptree_error &error) {
				error_message = error.what();
				return false;
			}
		}
		, error_message
	);
	if (!res && !m_cancel) {
		std::string message = GUI::format(_u8L("Could not check for a %1% update."), MEASURE_SECTION_NAME);
		if (!error_message.empty())
			message += "\n" + error_message;
		BOOST_LOG_TRIVIAL(error) << message;
		if (m_triggered_by_user && wxApp::GetInstance() != nullptr) {
			wxCommandEvent* evt = new wxCommandEvent(EVT_SLIC3R_APP_DOWNLOAD_FAILED);
			evt->SetString(message);
			GUI::wxGetApp().QueueEvent(evt);
		}
	}
}

AppUpdater::AppUpdater()
	: p(new priv())
{
}

AppUpdater::~AppUpdater()
{
	if (p && p->m_thread.joinable()) {
		p->m_cancel = true;
		p->m_thread.join();
	}
}

void AppUpdater::sync_version(const std::string& version_check_url, bool from_user)
{
	assert(p);
	if (p->m_thread.joinable()) {
		p->m_cancel = true;
		p->m_thread.join();
	}
	p->m_triggered_by_user = from_user;
	p->m_cancel = false;
	p->m_thread = std::thread(
		[this, version_check_url]() {
			p->version_check(version_check_url);
		});
}

bool AppUpdater::get_triggered_by_user() const
{
	return p->get_triggered_by_user();
}

} //namespace Slic3r
