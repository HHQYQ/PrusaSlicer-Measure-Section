///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#pragma once
#include "MeshEdgeFinish.hpp"

namespace Slic3r::MeshEdgeFinish {
Surface make_cutter(const Analysis &, size_t, Operation, double,
    std::pair<size_t, size_t> &profile_faces, bool extend_bore);
}
