///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_ProjectRelease_hpp_
#define slic3r_ProjectRelease_hpp_

#include <array>
#include <charconv>
#include <optional>
#include <string_view>

namespace Slic3r::ProjectRelease {

inline constexpr char api_url[] = "https://api.github.com/repos/HHQYQ/PrusaSlicer-Measure-Section/releases/latest";
inline constexpr char page_url[] = "https://github.com/HHQYQ/PrusaSlicer-Measure-Section/releases/latest";

using Version = std::array<unsigned, 4>;

inline std::optional<Version> parse_version(std::string_view tag)
{
    if (!tag.empty() && tag.front() == 'v')
        tag.remove_prefix(1);
    constexpr std::string_view release_suffix = "-three-point-circle";
    if (tag.size() >= release_suffix.size() && tag.substr(tag.size() - release_suffix.size()) == release_suffix)
        tag.remove_suffix(release_suffix.size());

    Version version{};
    for (size_t i = 0; i < version.size(); ++i) {
        if (tag.empty())
            return std::nullopt;
        const char *end = tag.data() + tag.size();
        const auto [stop, error] = std::from_chars(tag.data(), end, version[i]);
        if (error != std::errc{} || (i + 1 == version.size() ? stop != end : stop == end || *stop != '.'))
            return std::nullopt;
        if (stop != end)
            tag.remove_prefix(size_t(stop - tag.data()) + 1);
    }
    return version;
}

} // namespace Slic3r::ProjectRelease
#endif
