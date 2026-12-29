///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "PinnedMeasurementsOverlay.hpp"

#include "Camera.hpp"
#include "MeshUtils.hpp"
#include "I18N.hpp"
#include "ImGuiWrapper.hpp"
#include "GUI_ObjectManipulation.hpp"
#include "Gizmos/GLGizmoBase.hpp"
#include "Gizmos/GLGizmoEdgeFinish.hpp"
#include "Gizmos/GLGizmoFaceEdit.hpp"
#include "libslic3r/Geometry.hpp"
#include "libslic3r/Model.hpp"

#include <imgui/imgui.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace Slic3r::GUI::PinnedMeasurementsOverlay {

namespace {

std::string format_number(double val, int decimals)
{
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*f", decimals, val);
    return std::string(buf);
}

std::optional<ImVec2> project_to_screen(const Vec3d &world_pt, const Matrix4d &pv, const std::array<int, 4> &viewport)
{
    const Eigen::Vector4d clip = pv * Eigen::Vector4d(world_pt.x(), world_pt.y(), world_pt.z(), 1.0);
    if (std::abs(clip.w()) <= 1e-12 || clip.w() <= 0.0)
        return std::nullopt;
    const Vec3d ndc = clip.head<3>() / clip.w();
    if (ndc.z() < -1.0 || ndc.z() > 1.0)
        return std::nullopt;
    const float sx = float(viewport[0] + (ndc.x() * 0.5 + 0.5) * viewport[2]);
    const float sy = float(viewport[1] + (1.0 - (ndc.y() * 0.5 + 0.5)) * viewport[3]);
    return ImVec2(sx, sy);
}

std::string format_scalar(double raw, PinnedMeasure::ValueUnit unit, bool use_inches)
{
    if (unit == PinnedMeasure::ValueUnit::Radians)
        return format_number(Geometry::rad2deg(raw), 2) + "°";
    const double scale = use_inches ? ObjectManipulation::mm_to_in : 1.0;
    const int decimals = use_inches ? 4 : 3;
    return format_number(raw * scale, decimals) + (use_inches ? " in" : " mm");
}

std::string format_signed_scalar(double raw, PinnedMeasure::ValueUnit unit, bool use_inches)
{
    if (unit == PinnedMeasure::ValueUnit::Radians) {
        const double deg = Geometry::rad2deg(raw);
        return (deg >= 0.0 ? "+" : "") + format_number(deg, 2) + "°";
    }
    const double scale = use_inches ? ObjectManipulation::mm_to_in : 1.0;
    const double scaled = raw * scale;
    const int decimals = use_inches ? 4 : 3;
    return (scaled >= 0.0 ? "+" : "") + format_number(scaled, decimals) + (use_inches ? " in" : " mm");
}

std::string format_fillet_radius_value(const PinnedMeasure::EvaluatedItem &eval, bool use_inches, bool include_delta)
{
    const auto format_r_and_d = [&](double diameter) {
        return "R " + format_scalar(0.5 * diameter, eval.unit, use_inches)
             + " (Ø " + format_scalar(diameter, eval.unit, use_inches) + ")";
    };
    if (eval.has_preview && eval.preview_value.has_value()) {
        const double delta = eval.preview_delta.value_or(*eval.preview_value - eval.committed_value);
        constexpr double eps = 1e-4;
        if (std::abs(delta) > eps) {
            std::string s = "R " + format_scalar(0.5 * eval.committed_value, eval.unit, use_inches)
                          + " → R " + format_scalar(0.5 * *eval.preview_value, eval.unit, use_inches);
            if (include_delta)
                s += " (" + format_signed_scalar(0.5 * delta, eval.unit, use_inches) + ")";
            return s;
        }
        return format_r_and_d(*eval.preview_value);
    }
    return format_r_and_d(eval.value);
}

} // namespace

std::string format_item_value(const PinnedMeasure::EvaluatedItem &eval, bool use_inches, bool include_delta, bool symmetric_c)
{
    const std::string prefix = (eval.kind == PinnedMeasure::Kind::CircleDiameter) ? "Ø "
                             : (eval.kind == PinnedMeasure::Kind::Chamfer && symmetric_c) ? "C"
                             : "";
    if (eval.has_preview && eval.preview_value.has_value()) {
        const double delta = eval.preview_delta.value_or(*eval.preview_value - eval.committed_value);
        constexpr double eps = 1e-4;
        if (std::abs(delta) > eps) {
            std::string s = prefix + format_scalar(eval.committed_value, eval.unit, use_inches)
                          + " → " + prefix + format_scalar(*eval.preview_value, eval.unit, use_inches);
            if (include_delta)
                s += " (" + format_signed_scalar(delta, eval.unit, use_inches) + ")";
            return s;
        }
        return prefix + format_scalar(*eval.preview_value, eval.unit, use_inches);
    }
    return prefix + format_scalar(eval.value, eval.unit, use_inches);
}

std::string format_item_summary(const PinnedMeasure::Item &item, const PinnedMeasure::EvaluatedItem &eval, bool use_inches)
{
    std::string head = item.label.empty() ? ("#" + std::to_string(item.id)) : item.label;
    const bool sym_c = (item.kind == PinnedMeasure::Kind::Chamfer && item.prefer_strict_distance);
    const bool fillet_r = (item.kind == PinnedMeasure::Kind::CircleDiameter && item.prefer_strict_distance);
    const auto val_str = [&]() {
        return fillet_r ? format_fillet_radius_value(eval, use_inches, true)
                        : format_item_value(eval, use_inches, true, sym_c);
    };
    switch (eval.status) {
    case PinnedMeasure::EvalStatus::Valid:
        return head + ": " + val_str();
    case PinnedMeasure::EvalStatus::HiddenBySection:
        return head + ": " + val_str() + " [" + _u8L("Hidden by section") + "]";
    case PinnedMeasure::EvalStatus::InvalidatedBySection:
        return head + ": " + _u8L("Invalidated by section change");
    case PinnedMeasure::EvalStatus::InvalidatedGeometry:
        return head + ": " + (eval.status_reason.empty() ? _u8L("Datum invalidated") : eval.status_reason);
    }
    return head;
}

PinnedMeasure::SectionSnapshot make_section_snapshot(const std::array<ClippingPlane, 2> &section_planes)
{
    const bool active = section_planes[0].is_active();
    const std::array<double, 4> p0 = section_planes[0].get_data();
    const std::array<double, 4> p1 = section_planes[1].is_active()
        ? section_planes[1].get_data()
        : std::array<double, 4>{0., 0., 1., std::numeric_limits<double>::max()};
    return PinnedMeasure::SectionSnapshot::from_plane_data(active, p0, p1);
}

std::vector<PinnedMeasure::VolumeEvalInput> build_object_eval_inputs(
    const ModelObject &object,
    size_t instance_idx,
    const GLGizmoBase *active_gizmo)
{
    std::vector<PinnedMeasure::VolumeEvalInput> inputs;
    if (instance_idx >= object.instances.size())
        return inputs;
    const Transform3d inst_matrix = object.instances[instance_idx]->get_matrix();
    const auto *face_gizmo = dynamic_cast<const GLGizmoFaceEdit*>(active_gizmo);
    const auto *edge_gizmo = dynamic_cast<const GLGizmoEdgeFinish*>(active_gizmo);

    inputs.reserve(object.volumes.size());
    for (const ModelVolume *vol : object.volumes) {
        if (!vol)
            continue;
        const Transform3d world_pose = inst_matrix * vol->get_matrix();
        if (face_gizmo) {
            if (auto pv = face_gizmo->preview_eval_input(*vol, world_pose)) {
                inputs.push_back(*pv);
                continue;
            }
        }
        if (edge_gizmo) {
            if (auto pv = edge_gizmo->preview_eval_input(*vol, world_pose)) {
                inputs.push_back(*pv);
                continue;
            }
        }
        PinnedMeasure::VolumeEvalInput in;
        in.volume_uid = vol->id().id;
        in.committed_mesh = &vol->mesh().its;
        in.world_trafo = world_pose;
        inputs.push_back(in);
    }
    return inputs;
}

void render(
    const Model &model,
    const Camera &camera,
    const std::array<ClippingPlane, 2> &section_planes,
    const GLGizmoBase *active_gizmo,
    bool use_inches,
    float style_scaling)
{
    bool any_visible = false;
    for (const ModelObject *obj : model.objects) {
        if (obj && obj->show_pinned_measurements && !obj->pinned_measurements.empty()) {
            any_visible = true;
            break;
        }
    }
    if (!any_visible)
        return;

    ImDrawList *draw = ImGui::GetBackgroundDrawList();
    if (!draw)
        return;

    const PinnedMeasure::SectionSnapshot section = make_section_snapshot(section_planes);
    const Matrix4d pv = camera.get_projection_matrix().matrix() * camera.get_view_matrix().matrix();
    const std::array<int, 4> viewport = camera.get_viewport();
    const float pad_x = 6.0f * style_scaling;
    const float pad_y = 3.0f * style_scaling;
    const float rounding = 4.0f * style_scaling;
    const float dot_r = 3.5f * style_scaling;
    const ImVec2 vp_min{float(viewport[0]), float(viewport[1])};
    const ImVec2 vp_max{vp_min.x + float(viewport[2]), vp_min.y + float(viewport[3])};
    struct LabelBox {
        float x0, y0, x1, y1;
        bool overlaps(const LabelBox &o) const noexcept
        {
            return !(x1 < o.x0 || x0 > o.x1 || y1 < o.y0 || y0 > o.y1);
        }
    };
    std::vector<LabelBox> placed_labels;
    draw->PushClipRect(vp_min, vp_max, true);

    for (const ModelObject *obj : model.objects) {
        if (!obj || !obj->show_pinned_measurements || obj->pinned_measurements.empty())
            continue;
        for (size_t inst_idx = 0; inst_idx < obj->instances.size(); ++inst_idx) {
            const auto inputs = build_object_eval_inputs(*obj, inst_idx, active_gizmo);
            const auto evals = PinnedMeasure::evaluate_items(obj->pinned_measurements, inputs, section);
            for (size_t i = 0; i < obj->pinned_measurements.size() && i < evals.size(); ++i) {
                const auto &item = obj->pinned_measurements[i];
                const auto &eval = evals[i];
                if (!item.visible)
                    continue;

                const bool is_invalid = (eval.status == PinnedMeasure::EvalStatus::InvalidatedGeometry ||
                                         eval.status == PinnedMeasure::EvalStatus::InvalidatedBySection);
                const bool is_hidden = (eval.status == PinnedMeasure::EvalStatus::HiddenBySection);
                const bool is_changed = eval.has_preview && eval.preview_delta.has_value() &&
                                        std::abs(*eval.preview_delta) > 1e-4;

                ImU32 line_color = IM_COL32(24, 215, 225, 235);
                ImU32 bg_color   = IM_COL32(22, 32, 42, 215);
                ImU32 txt_color  = IM_COL32(235, 248, 255, 255);
                if (is_invalid) {
                    line_color = IM_COL32(255, 92, 62, 230);
                    bg_color   = IM_COL32(72, 26, 20, 225);
                    txt_color  = IM_COL32(255, 206, 194, 255);
                } else if (is_hidden) {
                    line_color = IM_COL32(150, 160, 172, 130);
                    bg_color   = IM_COL32(36, 40, 46, 170);
                    txt_color  = IM_COL32(185, 195, 205, 220);
                } else if (is_changed) {
                    line_color = IM_COL32(255, 196, 48, 245);
                    bg_color   = IM_COL32(62, 44, 12, 232);
                    txt_color  = IM_COL32(255, 236, 168, 255);
                } else if (item.kind == PinnedMeasure::Kind::CircleDistance && item.unit == PinnedMeasure::ValueUnit::Millimeters) {
                    switch (item.circle_distance_component) {
                    case PinnedMeasure::CircleDistanceComponent::DeltaX:
                        line_color = IM_COL32(255, 132, 126, 235);
                        bg_color   = IM_COL32(48, 26, 26, 215);
                        txt_color  = IM_COL32(255, 224, 222, 255);
                        break;
                    case PinnedMeasure::CircleDistanceComponent::DeltaY:
                        line_color = IM_COL32(139, 225, 129, 235);
                        bg_color   = IM_COL32(22, 42, 24, 215);
                        txt_color  = IM_COL32(224, 255, 220, 255);
                        break;
                    case PinnedMeasure::CircleDistanceComponent::DeltaZ:
                        line_color = IM_COL32(127, 187, 255, 235);
                        bg_color   = IM_COL32(20, 32, 50, 215);
                        txt_color  = IM_COL32(220, 238, 255, 255);
                        break;
                    case PinnedMeasure::CircleDistanceComponent::Center3D:
                    default:
                        break;
                    }
                }

                if (!is_invalid && !is_hidden) {
                    if (item.kind == PinnedMeasure::Kind::CircleDiameter &&
                        eval.world_first.has_value() &&
                        eval.world_first->get_type() == Measure::SurfaceFeatureType::Circle) {
                        const auto [center, radius, normal_raw] = eval.world_first->get_circle();
                        const Vec3d normal = normal_raw.normalized();
                        const Vec3d axis_x = (std::abs(normal.z()) < 0.9 ? normal.cross(Vec3d::UnitZ()) : normal.cross(Vec3d::UnitX())).normalized();
                        const Vec3d axis_y = normal.cross(axis_x);
                        constexpr int segments = 96;
                        std::vector<ImVec2> run;
                        run.reserve(segments + 1);
                        auto flush_run = [&]() {
                            if (run.size() >= 2) {
                                draw->AddPolyline(run.data(), int(run.size()), IM_COL32(12, 16, 22, 200), 0, 4.5f * style_scaling);
                                draw->AddPolyline(run.data(), int(run.size()), line_color, 0, 2.2f * style_scaling);
                            }
                            run.clear();
                        };
                        for (int s = 0; s <= segments; ++s) {
                            const double a = 2.0 * PI * double(s % segments) / double(segments);
                            const Vec3d pt = center + radius * (std::cos(a) * axis_x + std::sin(a) * axis_y);
                            if (const auto sp = project_to_screen(pt, pv, viewport))
                                run.push_back(*sp);
                            else
                                flush_run();
                        }
                        flush_run();
                        if (const auto s_center = project_to_screen(center, pv, viewport))
                            draw->AddCircleFilled(*s_center, dot_r, line_color);
                    } else {
                        const auto s_from = project_to_screen(eval.world_from, pv, viewport);
                        const auto s_to   = project_to_screen(eval.world_to, pv, viewport);
                        if (s_from && s_to) {
                            const float dx = s_to->x - s_from->x;
                            const float dy = s_to->y - s_from->y;
                            if (dx * dx + dy * dy >= 36.0f * style_scaling * style_scaling) {
                                draw->AddLine(*s_from, *s_to, IM_COL32(12, 16, 22, 200), 4.5f * style_scaling);
                                draw->AddLine(*s_from, *s_to, line_color, 2.2f * style_scaling);
                            }
                            draw->AddCircleFilled(*s_from, dot_r, line_color);
                            draw->AddCircleFilled(*s_to, dot_r, line_color);
                        }
                    }
                }

                Vec3d anchor_pt = eval.world_label;
                if (is_invalid) {
                    // Best-effort anchor position for showing the invalid badge near the original feature.
                    for (const auto &in : inputs)
                        if (in.volume_uid == item.first.volume_uid) {
                            anchor_pt = in.world_trafo * item.first.p1;
                            break;
                        }
                }
                const auto s_label = project_to_screen(anchor_pt, pv, viewport);
                if (!s_label)
                    continue;
                const std::string text = format_item_summary(item, eval, use_inches);
                const ImVec2 ts = ImGui::CalcTextSize(text.c_str());
                const float box_w = ts.x + 2.0f * pad_x;
                const float box_h = ts.y + 2.0f * pad_y;
                const float step_y = box_h + 4.0f * style_scaling;
                const float base_x = s_label->x - 0.5f * box_w;
                const float base_y = s_label->y - box_h - 6.0f * style_scaling;
                LabelBox chosen{
                    std::clamp(base_x, vp_min.x, std::max(vp_min.x, vp_max.x - box_w)),
                    std::clamp(base_y, vp_min.y, std::max(vp_min.y, vp_max.y - box_h)),
                    0.f, 0.f};
                chosen.x1 = chosen.x0 + box_w;
                chosen.y1 = chosen.y0 + box_h;
                for (int attempt = 0; attempt < 16; ++attempt) {
                    const int ring = (attempt + 1) / 2;
                    const float dy = (attempt == 0) ? 0.f : ((attempt & 1) ? -float(ring) * step_y : float(ring) * step_y);
                    LabelBox cand{
                        std::clamp(base_x, vp_min.x, std::max(vp_min.x, vp_max.x - box_w)),
                        std::clamp(base_y + dy, vp_min.y, std::max(vp_min.y, vp_max.y - box_h)),
                        0.f, 0.f};
                    cand.x1 = cand.x0 + box_w;
                    cand.y1 = cand.y0 + box_h;
                    if (std::none_of(placed_labels.begin(), placed_labels.end(),
                                     [&](const LabelBox &used) { return used.overlaps(cand); })) {
                        chosen = cand;
                        break;
                    }
                }
                placed_labels.push_back(chosen);
                const ImVec2 box_min(chosen.x0, chosen.y0);
                const ImVec2 box_max(chosen.x1, chosen.y1);
                draw->AddRectFilled(box_min, box_max, bg_color, rounding);
                draw->AddRect(box_min, box_max, line_color, rounding, 0, 1.2f * style_scaling);
                draw->AddText(ImVec2(box_min.x + pad_x, box_min.y + pad_y), txt_color, text.c_str());
            }
        }
    }
    draw->PopClipRect();
}

void render_preview_summary(
    const ModelObject &object,
    size_t instance_idx,
    const std::array<ClippingPlane, 2> &section_planes,
    const GLGizmoBase *active_gizmo,
    bool use_inches,
    float wrap_width)
{
    if (object.pinned_measurements.empty())
        return;
    const auto section = make_section_snapshot(section_planes);
    const auto inputs = build_object_eval_inputs(object, instance_idx, active_gizmo);
    const auto evals = PinnedMeasure::evaluate_items(object.pinned_measurements, inputs, section);
    bool header_shown = false;
    for (size_t i = 0; i < object.pinned_measurements.size() && i < evals.size(); ++i) {
        const auto &item = object.pinned_measurements[i];
        const auto &eval = evals[i];
        const bool is_invalid = (eval.status == PinnedMeasure::EvalStatus::InvalidatedGeometry ||
                                 eval.status == PinnedMeasure::EvalStatus::InvalidatedBySection);
        const bool is_changed = eval.has_preview && eval.preview_delta.has_value() &&
                                std::abs(*eval.preview_delta) > 1e-4;
        if (!is_invalid && !is_changed)
            continue;
        if (!header_shown) {
            ImGui::Separator();
            ImGuiPureWrap::text(_u8L("Pinned measurements affected:"));
            header_shown = true;
        }
        const ImVec4 color = is_invalid ? ImVec4(1.f, 0.45f, 0.35f, 1.f) : ImVec4(1.f, 0.85f, 0.25f, 1.f);
        ImGui::PushTextWrapPos(ImGui::GetCursorPos().x + wrap_width);
        ImGuiPureWrap::text_colored(color, format_item_summary(item, eval, use_inches));
        ImGui::PopTextWrapPos();
    }
}

} // namespace Slic3r::GUI::PinnedMeasurementsOverlay
