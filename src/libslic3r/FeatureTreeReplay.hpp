///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#pragma once

#include "MeshEditRecipe.hpp"
#include <atomic>

namespace Slic3r::MeshEditRecipe {
bool edit_parameter(Step &step, size_t stage, double value);
ReplayResult replay_tree(const indexed_triangle_set &, const StepTopology *, const Transform3d &,
    const std::vector<Step> &, const MeshEdgeFinish::Cancelled &, Step *edited, std::atomic<size_t> *progress = nullptr, size_t offset = 0);

// One checkpoint per tree. Only successful, unsuppressed prefixes can be
// resumed without carrying failure and dependency zones into the suffix.
struct FeatureTreeReplay {
    std::atomic<size_t> progress{0};
    std::weak_ptr<const indexed_triangle_set> base;
    std::weak_ptr<const StepTopology> topology;
    Transform3d pose = Transform3d::Identity();
    std::string key;
    ReplayResult prefix;

    ReplayResult run(const std::shared_ptr<const indexed_triangle_set> &mesh,
        const std::shared_ptr<const StepTopology> &topo, const Transform3d &world,
        const std::vector<Step> &steps, size_t changed, const MeshEdgeFinish::Cancelled &cancelled, Step *edited = nullptr)
    {
        progress.store(0);
        if (changed == 0 || changed > steps.size() ||
            std::any_of(steps.begin(), steps.begin() + changed, [](const Step &s) { return s.suppressed; }))
            return replay_tree(*mesh, topo.get(), world, steps, cancelled, edited, &progress);

        VolumeRecipe before;
        before.steps.assign(steps.begin(), steps.begin() + changed);
        const std::string signature = before.encode_3mf();
        if (key != signature || base.lock() != mesh || topology.owner_before(topo) || topo.owner_before(topology) ||
            pose.matrix() != world.matrix()) {
            key.clear();
            prefix = replay_tree(*mesh, topo.get(), world, before.steps, cancelled, nullptr, &progress);
            if (prefix.cancelled || cancelled())
                return std::move(prefix);
            if (prefix.has_issues)
                return replay_tree(*mesh, topo.get(), world, steps, cancelled, edited, &progress);
            base = mesh;
            topology = topo;
            pose = world;
            key = signature;
        }
        if (changed == steps.size()) {
            progress.store(changed);
            return prefix;
        }
        auto result = replay_tree(prefix.mesh, prefix.step_topology.get(), world,
            std::vector<Step>(steps.begin() + changed, steps.end()), cancelled, edited, &progress, changed);
        result.reports.insert(result.reports.begin(), prefix.reports.begin(), prefix.reports.end());
        result.applied_count += prefix.applied_count;
        result.satisfied_count += prefix.satisfied_count;
        result.any_mesh_modified |= prefix.any_mesh_modified;
        return result;
    }
};
}
