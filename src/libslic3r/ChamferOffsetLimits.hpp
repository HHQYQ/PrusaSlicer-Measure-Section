///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#pragma once

#include "MeshFaceEdit.hpp"

namespace Slic3r::MeshFaceEdit {
std::optional<std::pair<double, double>> chamfer_offset_limits(const Analysis &data, int patch, OffsetAxis axis);
}
