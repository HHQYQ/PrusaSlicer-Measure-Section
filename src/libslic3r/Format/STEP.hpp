///|/ Copyright (c) Prusa Research 2022 Tomáš Mészáros @tamasmeszaros
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
// Original implementation of STEP format import created by Bambulab.
// https://github.com/bambulab/BambuStudio
// Forked off commit 1555904, modified by Prusa Research.

#ifndef slic3r_Format_STEP_hpp_
#define slic3r_Format_STEP_hpp_

#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace Slic3r {

class Model;
struct StepTopology;

//typedef std::function<void(int load_stage, int current, int total, bool& cancel)> ImportStepProgressFn;

// Load a step file into a provided model, optionally extracting per-volume analytical STEP surface topologies
// aligned 1:1 with the newly added ModelObject's volumes (entries are nullptr if an older OCCTWrapper lacks topology export).
// Inside deflections pair:
// * first value is linear deflection
// * second value is angle deflection
extern bool load_step_with_topologies(
    const char *path_str,
    Model *model,
    std::vector<std::shared_ptr<StepTopology>> *out_volume_topologies,
    std::optional<std::pair<double, double>> deflections = std::nullopt,
    bool force_legacy_loader = false);

// Load a step file into a provided model.
extern bool load_step(const char *path_str, Model *model /*LMBBS:, ImportStepProgressFn proFn = nullptr*/, std::optional<std::pair<double, double>> deflections = std::nullopt);

}; // namespace Slic3r

#endif /* slic3r_Format_STEP_hpp_ */
