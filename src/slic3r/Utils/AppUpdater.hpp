///|/ Copyright (c) Prusa Research 2022 David Kocík @kocikdav
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_AppUpdate_hpp_
#define slic3r_AppUpdate_hpp_

#include <memory>
#include <string>
#include "wx/event.h"

namespace Slic3r {

class AppUpdater
{
public:
	AppUpdater();
	~AppUpdater();
	AppUpdater(AppUpdater&&) = delete;
	AppUpdater(const AppUpdater&) = delete;
	AppUpdater& operator=(AppUpdater&&) = delete;
	AppUpdater& operator=(const AppUpdater&) = delete;

	// Checks the latest stable release metadata via HTTP.
	void sync_version(const std::string& version_check_url, bool from_user);

	// atomic bool
	bool get_triggered_by_user() const;
private:
	struct priv;
	std::unique_ptr<priv> p;
};

wxDECLARE_EVENT(EVT_SLIC3R_VERSION_ONLINE, wxCommandEvent);
wxDECLARE_EVENT(EVT_SLIC3R_APP_DOWNLOAD_FAILED, wxCommandEvent);
} //namespace Slic3r 
#endif
