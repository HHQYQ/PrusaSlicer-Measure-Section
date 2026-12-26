///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_PinnedMeasurementsOverlay_hpp_
#define slic3r_PinnedMeasurementsOverlay_hpp_

#include "libslic3r/PinnedMeasurement.hpp"

#include <array>
#include <string>
#include <vector>

namespace Slic3r {
class Model;
class ModelObject;
namespace GUI {

struct Camera;
class ClippingPlane;
class GLGizmoBase;

namespace PinnedMeasurementsOverlay {

std::string format_item_value(const PinnedMeasure::EvaluatedItem &eval, bool use_inches, bool include_delta = true, bool symmetric_c = false);
std::string format_item_summary(const PinnedMeasure::Item &item, const PinnedMeasure::EvaluatedItem &eval, bool use_inches);

PinnedMeasure::SectionSnapshot make_section_snapshot(const std::array<ClippingPlane, 2> &section_planes);

std::vector<PinnedMeasure::VolumeEvalInput> build_object_eval_inputs(
    const ModelObject &object,
    size_t instance_idx,
    const GLGizmoBase *active_gizmo);

void render(
    const Model &model,
    const Camera &camera,
    const std::array<ClippingPlane, 2> &section_planes,
    const GLGizmoBase *active_gizmo,
    bool use_inches,
    float style_scaling);

void render_preview_summary(
    const ModelObject &object,
    size_t instance_idx,
    const std::array<ClippingPlane, 2> &section_planes,
    const GLGizmoBase *active_gizmo,
    bool use_inches,
    float wrap_width);

} // namespace PinnedMeasurementsOverlay
} // namespace GUI
} // namespace Slic3r

#endif // slic3r_PinnedMeasurementsOverlay_hpp_
