# PrusaSlicer Measure & Section

Keep the release branch README's feature list and usage instructions synchronized with every change to user-facing features. Update the relevant version, entry point and limitations in the same change.

Commit each released feature update to the repository homepage README on the default `master` branch. Update the current version, Windows download links and feature summary, and link to the full instructions on the release branch.

Prepare and verify the local Windows build for user acceptance. Submit the accepted source, README, translations and CI updates to GitHub after the user confirms the build in use.

## Engineering Rules

- **Version single source of truth**: Keep `MEASURE_SECTION_DISPLAY_VERSION` in `version.inc` and `ProjectVersion` in `build-utils/project-branding.iss` aligned so splash screen, title bar, About dialog, installer, and PE metadata never diverge.
- **Geometry invariants**:
  - Never gate corner/collinearity filtering with `part_tolerance * segment_length`; use dimensionless turn-angle sine (`|u × v| > eps * |u| * |v|`) and bounded wall-normal floors (`>= 1e-3`).
  - Never assume ideal fixed facet/border counts (such as `facets.size() == 2`, `borders.size() == 5`, or `>= 5` arc points only).
  - Keep regression tests for large-part fine small holes, small coarse/noisy/split fillets (e.g. `R0.5`), `finish -> analyze/measure` round-trips, and negative rejections (flat faces, 2-segment bevels, `< 24`-segment coarse rims).
- **Measurement & pinned overlay consistency**:
  - Changes to `GLGizmoMeasure`, `PinnedMeasurementsOverlay`, or `PinnedMeasurement` must check all 5 modes (`Standard`, `Circles`, `CircleDistance`, `Perpendicular`, `Chamfer`) for: hover preview, click lock, hover-after-lock (no duplicate on the same feature), single-Undo pin parity (circles render as circles, `CircleDistance` supports `3D / ΔX / ΔY / ΔZ / α`), continuous measuring after pin, section clipping, scaling, and 3MF `v1`/`v2` backward compatibility.
- **Localization hygiene**:
  - Edit `resources/localization/zh_CN/PrusaSlicer_zh_CN.po` minimally without bulk re-wrapping unrelated lines; always recompile and verify `resources/localization/zh_CN/PrusaSlicer.mo`.
- **High-fan-out headers**:
  - Avoid editing `Model.hpp` or `PinnedMeasurement.hpp` unless data-model changes require it; keep UI rendering helpers in `.cpp`.
