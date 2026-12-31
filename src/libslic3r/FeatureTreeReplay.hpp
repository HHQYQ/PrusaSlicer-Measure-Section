///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#pragma once

#include "MeshEditRecipe.hpp"
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <string>
#include <vector>

namespace Slic3r::MeshEditRecipe {
bool edit_parameter(Step &step, size_t stage, double value);
ReplayResult replay_tree(const indexed_triangle_set &, const StepTopology *, const Transform3d &,
    const std::vector<Step> &, const MeshEdgeFinish::Cancelled &, Step *edited,
    std::atomic<size_t> *progress = nullptr, size_t offset = 0, const ReplayZones *initial_zones = nullptr);

// 8-entry LRU prefix checkpoint cache. Preserves failure, suppression, and
// dependency zones so suppressed upstream steps can still be cached cleanly.
struct FeatureTreeReplay {
    static constexpr size_t kMaxCacheEntries = 8;

    struct CacheEntry {
        std::weak_ptr<const indexed_triangle_set> base;
        std::weak_ptr<const StepTopology>         topology;
        Transform3d                               pose        = Transform3d::Identity();
        size_t                                    prefix_len  = 0;
        uint64_t                                  prefix_hash = 0;
        std::string                               prefix_sig;
        ReplayResult                              result;
    };

    std::atomic<size_t>    progress{0};
    size_t                 last_upstream_steps_executed = 0;
    size_t                 last_total_steps_executed    = 0;
    bool                   last_cache_hit               = false;
    std::vector<CacheEntry> entries;

    static uint64_t fnv1a_64(const std::string &s) noexcept
    {
        uint64_t h = 14695981039346656037ull;
        for (unsigned char c : s) {
            h ^= uint64_t(c);
            h *= 1099511628211ull;
        }
        return h;
    }

    static std::string encode_prefix_sig(const std::vector<Step> &steps, size_t len)
    {
        if (len == 0)
            return {};
        VolumeRecipe r;
        r.steps.assign(steps.begin(), steps.begin() + len);
        for (Step &s : r.steps) {
            // Strip volatile post-replay UI status/reason so sync_step_statuses()
            // never invalidates cached prefixes on subsequent toggles.
            s.last_status = TargetStatus::Applied;
            s.last_reason.clear();
        }
        return r.encode_3mf();
    }

    static void merge_into(const ReplayResult &prefix, ReplayResult &suffix_out)
    {
        suffix_out.reports.insert(suffix_out.reports.begin(), prefix.reports.begin(), prefix.reports.end());
        suffix_out.edited_holes.insert(suffix_out.edited_holes.begin(), prefix.edited_holes.begin(), prefix.edited_holes.end());
        suffix_out.applied_count     += prefix.applied_count;
        suffix_out.satisfied_count   += prefix.satisfied_count;
        suffix_out.skipped_count     += prefix.skipped_count;
        suffix_out.any_mesh_modified |= prefix.any_mesh_modified;
        suffix_out.has_issues        |= prefix.has_issues;
    }

    const CacheEntry* find_longest_prefix(
        const std::shared_ptr<const indexed_triangle_set> &mesh,
        const std::shared_ptr<const StepTopology>         &topo,
        const Transform3d                                 &world,
        const std::vector<Step>                           &steps,
        size_t                                             max_len)
    {
        size_t best_idx = entries.size();
        size_t best_len = 0;
        for (size_t i = 0; i < entries.size(); ++i) {
            const CacheEntry &e = entries[i];
            if (e.prefix_len == 0 || e.prefix_len > max_len || e.prefix_len <= best_len)
                continue;
            if (e.base.lock() != mesh || e.topology.owner_before(topo) || topo.owner_before(e.topology))
                continue;
            if (e.pose.matrix() != world.matrix())
                continue;
            const std::string sig = encode_prefix_sig(steps, e.prefix_len);
            const uint64_t    h   = fnv1a_64(sig);
            if (e.prefix_hash == h && e.prefix_sig == sig) {
                best_idx = i;
                best_len = e.prefix_len;
            }
        }
        if (best_idx < entries.size()) {
            if (best_idx != 0)
                std::rotate(entries.begin(), entries.begin() + best_idx, entries.begin() + best_idx + 1);
            return &entries.front();
        }
        return nullptr;
    }

    void store_checkpoint(
        const std::shared_ptr<const indexed_triangle_set> &mesh,
        const std::shared_ptr<const StepTopology>         &topo,
        const Transform3d                                 &world,
        const std::vector<Step>                           &steps,
        size_t                                             len,
        const ReplayResult                                &res)
    {
        if (len == 0 || res.cancelled)
            return;
        const std::string sig = encode_prefix_sig(steps, len);
        const uint64_t    h   = fnv1a_64(sig);
        for (auto it = entries.begin(); it != entries.end(); ++it) {
            if (it->prefix_len == len && it->prefix_hash == h && it->prefix_sig == sig &&
                it->base.lock() == mesh && !it->topology.owner_before(topo) && !topo.owner_before(it->topology) &&
                it->pose.matrix() == world.matrix()) {
                it->result = res;
                if (it != entries.begin())
                    std::rotate(entries.begin(), it, it + 1);
                return;
            }
        }
        if (entries.size() >= kMaxCacheEntries)
            entries.pop_back();
        entries.insert(entries.begin(), CacheEntry{mesh, topo, world, len, h, sig, res});
    }

    ReplayResult run(const std::shared_ptr<const indexed_triangle_set> &mesh,
        const std::shared_ptr<const StepTopology> &topo, const Transform3d &world,
        const std::vector<Step> &steps, size_t changed, const MeshEdgeFinish::Cancelled &cancelled, Step *edited = nullptr)
    {
        progress.store(0);
        last_upstream_steps_executed = 0;
        last_total_steps_executed    = 0;
        last_cache_hit               = false;

        if (!mesh || steps.empty())
            return ReplayResult{};

        const size_t n = steps.size();
        const size_t target_prefix = std::min(changed, n);

        // Find longest cached prefix up to target_prefix (if changed == 0, check up to n - 1 so warming
        // or re-running can still cache [0..n-1) without re-executing when toggling last step).
        const CacheEntry *hit = (target_prefix > 0)
            ? find_longest_prefix(mesh, topo, world, steps, target_prefix)
            : nullptr;

        ReplayResult prefix_res;
        size_t cur_len = 0;
        if (hit) {
            cur_len        = hit->prefix_len;
            prefix_res     = hit->result;
            last_cache_hit = true;
            progress.store(cur_len);
        }

        // Advance from cur_len to target_prefix (if target_prefix == n && n >= 2, stop at n - 1 first
        // so toggling the final step afterwards hits [0..n-1) with 0 upstream steps executed).
        const size_t first_stop = (target_prefix == n && n >= 2) ? (n - 1) : target_prefix;
        if (cur_len < first_stop) {
            const std::vector<Step> mid_steps(steps.begin() + cur_len, steps.begin() + first_stop);
            const indexed_triangle_set &start_mesh = (cur_len > 0) ? prefix_res.mesh : *mesh;
            const StepTopology *start_topo = (cur_len > 0) ? prefix_res.step_topology.get() : topo.get();
            const ReplayZones *start_zones = (cur_len > 0) ? &prefix_res.zones : nullptr;

            ReplayResult mid = replay_tree(start_mesh, start_topo, world, mid_steps, cancelled, nullptr, &progress, cur_len, start_zones);
            last_upstream_steps_executed += mid.reports.size();
            last_total_steps_executed    += mid.reports.size();
            if (cur_len > 0)
                merge_into(prefix_res, mid);
            prefix_res = std::move(mid);
            cur_len    = first_stop;
            if (prefix_res.cancelled || (cancelled && cancelled()))
                return prefix_res;
            store_checkpoint(mesh, topo, world, steps, cur_len, prefix_res);
        }

        if (cur_len == n)
            return prefix_res;

        // If we're running to the end of a multi-step tree (n >= 2) and cur_len < n - 1,
        // checkpoint at n - 1 so an immediate subsequent toggle of the final step executes 0 upstream steps.
        if (cur_len < n - 1 && n >= 2) {
            const std::vector<Step> pre_last(steps.begin() + cur_len, steps.begin() + (n - 1));
            const indexed_triangle_set &start_mesh = (cur_len > 0) ? prefix_res.mesh : *mesh;
            const StepTopology *start_topo = (cur_len > 0) ? prefix_res.step_topology.get() : topo.get();
            const ReplayZones *start_zones = (cur_len > 0) ? &prefix_res.zones : nullptr;

            ReplayResult mid = replay_tree(start_mesh, start_topo, world, pre_last, cancelled, edited, &progress, cur_len, start_zones);
            if (changed > cur_len) {
                const size_t up_end = std::min(changed, n - 1);
                if (up_end > cur_len)
                    last_upstream_steps_executed += std::min(mid.reports.size(), up_end - cur_len);
            }
            last_total_steps_executed += mid.reports.size();
            if (cur_len > 0)
                merge_into(prefix_res, mid);
            prefix_res = std::move(mid);
            cur_len    = n - 1;
            if (prefix_res.cancelled || (cancelled && cancelled()))
                return prefix_res;
            store_checkpoint(mesh, topo, world, steps, cur_len, prefix_res);
        }

        const std::vector<Step> suffix_steps(steps.begin() + cur_len, steps.end());
        const indexed_triangle_set &start_mesh = (cur_len > 0) ? prefix_res.mesh : *mesh;
        const StepTopology *start_topo = (cur_len > 0) ? prefix_res.step_topology.get() : topo.get();
        const ReplayZones *start_zones = (cur_len > 0) ? &prefix_res.zones : nullptr;

        ReplayResult result = replay_tree(start_mesh, start_topo, world, suffix_steps, cancelled, edited, &progress, cur_len, start_zones);
        if (changed > cur_len)
            last_upstream_steps_executed += std::min(result.reports.size(), changed - cur_len);
        last_total_steps_executed += result.reports.size();
        if (cur_len > 0)
            merge_into(prefix_res, result);
        if (!result.cancelled && (!cancelled || !cancelled()))
            store_checkpoint(mesh, topo, world, steps, n, result);
        return result;
    }
};
}
