///|/ Copyright (c) Prusa Research 2022 Lukáš Matěna @lukasmatena, Tomáš Mészáros @tamasmeszaros
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "STEP.hpp"
#include "occt_wrapper/OCCTWrapper.hpp"

#include "libslic3r/Model.hpp"
#include "libslic3r/StepTopology.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/Utils.hpp"

#include <boost/algorithm/string/predicate.hpp>
#include <boost/dll/runtime_symbol_info.hpp>
#include <boost/filesystem.hpp>
#include <boost/log/trivial.hpp>

#include <functional>
#include <string>
#include <vector>

#ifdef _WIN32
    #ifndef NOMINMAX
        #define NOMINMAX
    #endif
    #include <windows.h>
#else
    #include <dlfcn.h>
#endif

namespace Slic3r {

#if __APPLE__
extern "C" bool load_step_internal(const char *path, OCCTResult *res, std::optional<std::pair<double, double>> deflections);
extern "C" bool load_step_with_topology(const char *path, OCCTResult *res, std::vector<OCCTVolumeTopology> *topologies, std::optional<std::pair<double, double>> deflections);
#endif

namespace {

struct StepLoaderFns {
    LoadStepTopologyFn load_with_topology = nullptr;
    LoadStepFn         load_legacy        = nullptr;
};

#ifndef __APPLE__
std::vector<boost::filesystem::path> candidate_occt_wrapper_paths(const char *lib_filename)
{
    std::vector<boost::filesystem::path> candidates;
    const boost::filesystem::path prog_dir = boost::dll::program_location().parent_path();
    candidates.push_back(prog_dir / lib_filename);

    // Support CTest build-tree layouts (e.g. <build>/tests/Release/*.exe loading <build>/src/Release/OCCTWrapper.dll).
    const boost::filesystem::path config_name = prog_dir.filename();
    boost::filesystem::path       anc         = prog_dir.parent_path();
    for (int depth = 0; depth < 4 && !anc.empty(); ++depth) {
        if (!config_name.empty())
            candidates.push_back(anc / "src" / config_name / lib_filename);
        candidates.push_back(anc / "src" / lib_filename);
        if (anc == anc.parent_path())
            break;
        anc = anc.parent_path();
    }
    return candidates;
}
#endif

const StepLoaderFns& get_step_loader_fns()
{
    static StepLoaderFns fns;
    static bool          initialized = false;

    if (!initialized) {
        constexpr const char *topo_fn_name   = "load_step_with_topology";
        constexpr const char *legacy_fn_name = "load_step_internal";

#ifdef _WIN32
        HMODULE module = NULL;
        for (const boost::filesystem::path &candidate : candidate_occt_wrapper_paths("OCCTWrapper.dll")) {
            boost::system::error_code ec;
            if (boost::filesystem::exists(candidate, ec) && !ec) {
                module = LoadLibraryExW(candidate.wstring().c_str(), NULL, LOAD_WITH_ALTERED_SEARCH_PATH);
                if (module != NULL)
                    break;
            }
        }
        if (module == NULL)
            module = LoadLibraryW(L"OCCTWrapper.dll");
        if (module == NULL)
            throw Slic3r::RuntimeError("Cannot load OCCTWrapper.dll");

        FARPROC topo_proc   = GetProcAddress(module, topo_fn_name);
        FARPROC legacy_proc = GetProcAddress(module, legacy_fn_name);
        if (topo_proc != NULL)
            fns.load_with_topology = reinterpret_cast<LoadStepTopologyFn>(topo_proc);
        if (legacy_proc != NULL)
            fns.load_legacy = reinterpret_cast<LoadStepFn>(legacy_proc);

        if (fns.load_with_topology == nullptr && fns.load_legacy == nullptr) {
            const DWORD ec = GetLastError();
            FreeLibrary(module);
            throw Slic3r::RuntimeError(std::string("Cannot load function from OCCTWrapper.dll: ") + legacy_fn_name
                                       + "\n\nError code: " + std::to_string(ec));
        }
        if (fns.load_with_topology == nullptr) {
            BOOST_LOG_TRIVIAL(warning)
                << "OCCTWrapper.dll does not export " << topo_fn_name
                << "; falling back to legacy " << legacy_fn_name << " without analytical STEP topology.";
        }
#elif __APPLE__
        (void)topo_fn_name;
        (void)legacy_fn_name;
        fns.load_with_topology = &load_step_with_topology;
        fns.load_legacy        = &load_step_internal;
#else
        void *plugin_ptr = nullptr;
        for (const boost::filesystem::path &candidate : candidate_occt_wrapper_paths("OCCTWrapper.so")) {
            boost::system::error_code ec;
            if (boost::filesystem::exists(candidate, ec) && !ec) {
                plugin_ptr = dlopen(candidate.c_str(), RTLD_NOW | RTLD_GLOBAL);
                if (plugin_ptr != nullptr)
                    break;
            }
        }
        if (plugin_ptr == nullptr)
            plugin_ptr = dlopen("OCCTWrapper.so", RTLD_NOW | RTLD_GLOBAL);
        if (plugin_ptr == nullptr)
            throw Slic3r::RuntimeError(std::string("Cannot load OCCTWrapper.so:\n\n") + dlerror());

        fns.load_with_topology = reinterpret_cast<LoadStepTopologyFn>(dlsym(plugin_ptr, topo_fn_name));
        fns.load_legacy        = reinterpret_cast<LoadStepFn>(dlsym(plugin_ptr, legacy_fn_name));

        if (fns.load_with_topology == nullptr && fns.load_legacy == nullptr) {
            const char *err = dlerror();
            dlclose(plugin_ptr);
            throw Slic3r::RuntimeError(std::string("Cannot load function from OCCTWrapper.so: ") + legacy_fn_name
                                       + "\n\n" + (err ? err : ""));
        }
        if (fns.load_with_topology == nullptr) {
            BOOST_LOG_TRIVIAL(warning)
                << "OCCTWrapper.so does not export " << topo_fn_name
                << "; falling back to legacy " << legacy_fn_name << " without analytical STEP topology.";
        }
#endif
        initialized = true;
    }

    return fns;
}

} // namespace

bool load_step_with_topologies(
    const char                                  *path,
    Model                                       *model,
    std::vector<std::shared_ptr<StepTopology>>  *out_volume_topologies,
    std::optional<std::pair<double, double>>     deflections,
    bool                                         force_legacy_loader)
{
    if (out_volume_topologies != nullptr)
        out_volume_topologies->clear();
    if (path == nullptr || model == nullptr)
        return false;

    const StepLoaderFns &fns = get_step_loader_fns();
    const bool use_topology_loader = (!force_legacy_loader && fns.load_with_topology != nullptr);
    if (!use_topology_loader && fns.load_legacy == nullptr)
        return false;

    OCCTResult                      occt_object;
    std::vector<OCCTVolumeTopology> occt_topologies;
    const bool loaded = use_topology_loader
        ? fns.load_with_topology(path, &occt_object, &occt_topologies, deflections)
        : fns.load_legacy(path, &occt_object, deflections);

    if (!loaded || occt_object.volumes.empty())
        return false;

    if (boost::algorithm::iends_with(occt_object.object_name, ".stp")
        || boost::algorithm::iends_with(occt_object.object_name, ".step")) {
        const size_t dot_pos = occt_object.object_name.rfind('.');
        if (dot_pos != std::string::npos && dot_pos > 0)
            occt_object.object_name.erase(dot_pos);
    }
    if (occt_object.object_name.empty())
        occt_object.object_name = "STEP_Object";

    ModelObject *new_object = model->add_object();
    new_object->input_file  = path;
    new_object->name        = occt_object.object_name;

    const bool have_raw_topologies = use_topology_loader
        && (occt_topologies.size() == occt_object.volumes.size());
    if (out_volume_topologies != nullptr)
        out_volume_topologies->reserve(occt_object.volumes.size());

    for (size_t i = 0; i < occt_object.volumes.size(); ++i) {
        TriangleMesh                  triangle_mesh;
        std::shared_ptr<StepTopology> vol_topo;

        if (have_raw_topologies) {
            // Preserve raw_facets before TriangleMesh::from_facets moves and repairs the facet buffer in-place.
            std::vector<stl_facet> facets_for_mesh = occt_object.volumes[i].facets;
            triangle_mesh.from_facets(std::move(facets_for_mesh));
            vol_topo = StepTopology::from_occt_repair_safe(
                occt_object.volumes[i].facets,
                occt_topologies[i],
                triangle_mesh.its);
        } else {
            triangle_mesh.from_facets(std::move(occt_object.volumes[i].facets));
        }

        ModelVolume *new_volume = new_object->add_volume(std::move(triangle_mesh));
        // add_volume centers the mesh and stores the inverse shift on the volume.
        if (vol_topo) {
            vol_topo = vol_topo->transformed(new_volume->get_matrix().inverse(), false, new_volume->mesh().its);
            new_volume->set_step_topology(vol_topo);
        }
        new_volume->name = occt_object.volumes[i].volume_name.empty()
                         ? std::string("Part") + std::to_string(i + 1)
                         : occt_object.volumes[i].volume_name;
        new_volume->source.input_file = path;
        new_volume->source.object_idx = static_cast<int>(model->objects.size()) - 1;
        new_volume->source.volume_idx = static_cast<int>(new_object->volumes.size()) - 1;
        if (deflections.has_value()) {
            new_volume->source.has_step_deflections   = true;
            new_volume->source.step_linear_deflection = deflections->first;
            new_volume->source.step_angle_deflection  = deflections->second;
        }

        if (out_volume_topologies != nullptr)
            out_volume_topologies->push_back(std::move(vol_topo));
    }

    return true;
}

bool load_step(const char *path, Model *model /*BBS:, ImportStepProgressFn proFn*/, std::optional<std::pair<double, double>> deflections)
{
    return load_step_with_topologies(path, model, nullptr, deflections);
}

}; // namespace Slic3r
