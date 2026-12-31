///|/ Copyright (c) Prusa Research 2018 - 2023 Vojtěch Bubník @bubnikv, Lukáš Matěna @lukasmatena, Oleksandra Iushchenko @YuSanka, Enrico Turri @enricoturri1966, Tomáš Mészáros @tamasmeszaros, David Kocík @kocikdav, Lukáš Hejl @hejllukas, Pavel Mikuš @Godrak, Filip Sykala @Jony01, Vojtěch Král @vojtechkral
///|/ Copyright (c) 2022 Michael Kirsch
///|/ Copyright (c) 2021 Boleslaw Ciesielski
///|/ Copyright (c) 2019 John Drake @foxox
///|/
///|/ ported from lib/Slic3r/GUI/Plater.pm:
///|/ Copyright (c) Prusa Research 2016 - 2019 Vojtěch Bubník @bubnikv, Vojtěch Král @vojtechkral, Enrico Turri @enricoturri1966, Oleksandra Iushchenko @YuSanka, Lukáš Matěna @lukasmatena, Tomáš Mészáros @tamasmeszaros
///|/ Copyright (c) 2018 Martin Loidl @LoidlM
///|/ Copyright (c) 2017 Matthias Gazzari @qtux
///|/ Copyright (c) Slic3r 2012 - 2016 Alessandro Ranellucci @alranel
///|/ Copyright (c) 2017 Joseph Lenox @lordofhyphens
///|/ Copyright (c) 2015 Daren Schwenke
///|/ Copyright (c) 2014 Mark Hindess
///|/ Copyright (c) 2012 Mike Sheldrake @mesheldrake
///|/ Copyright (c) 2012 Henrik Brix Andersen @henrikbrixandersen
///|/ Copyright (c) 2012 Sam Wong
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "Sidebar.hpp"
#include "FrequentlyChangedParameters.hpp"
#include "Plater.hpp"

#include <cstddef>
#include <string>
#include <boost/algorithm/string.hpp>

#include <wx/sizer.h>
#include <wx/textctrl.h>
#include <wx/dialog.h>
#include <wx/stattext.h>
#include <wx/button.h>
#include <wx/checkbox.h>
#include <wx/scrolwin.h>
#include <wx/timer.h>
#include <wx/bmpcbox.h>
#include <wx/statbox.h>
#include <wx/statbmp.h>
#include <wx/wupdlock.h> // IWYU pragma: keep
#include <atomic>
#include <chrono>
#include <filesystem>
#include <future>
#include <sstream>
#include "libslic3r/MultipleBeds.hpp"
#include "libslic3r/FeatureTreeReplay.hpp"
#include "libslic3r/PinnedMeasurement.hpp"
#include "slic3r/GUI/GLCanvas3D.hpp"
#include "wx/generic/stattextg.h"
#ifdef _WIN32
#include <wx/richtooltip.h>
#include <wx/custombgwin.h>
#include <wx/popupwin.h>
#endif

#include "libslic3r/libslic3r.h"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "libslic3r/SLAPrint.hpp"
#include "libslic3r/PresetBundle.hpp"
#include "libslic3r/ModelProcessing.hpp"
#include "libslic3r/SLA/Workflows.hpp"

#include "GUI.hpp"
#include "GUI_App.hpp"
#include "GUI_ObjectList.hpp"
#include "GUI_ObjectManipulation.hpp"
#include "GUI_ObjectLayers.hpp"
#include "wxExtensions.hpp"
#include "format.hpp"
#include "Selection.hpp"
#include "Tab.hpp"
#include "I18N.hpp"

#include "NotificationManager.hpp"
#include "PresetComboBoxes.hpp"
#include "MsgDialog.hpp"
#include "FullSpectrumDialog.hpp"
#include "MainFrame.hpp"

using Slic3r::Preset;
using Slic3r::GUI::format_wxstr;

namespace Slic3r {
namespace GUI {

static bool
renumber_virtual_extruders(Plater& plater, unsigned int num_physical, bool take_snapshot = false)
{
    Model& model = plater.model();
    if (model.virtual_extruders.empty()) {
        return false;
    }

    std::map<unsigned int, unsigned int> remap;
    unsigned int next_id = num_physical + 1;
    for (FullSpectrum::VirtualExtruder& ve : model.virtual_extruders) {
        if (ve.id != next_id) {
            remap[ve.id] = next_id;
            ve.id        = next_id;
        }

        ++next_id;
    }

    if (remap.empty()) {
        return false;
    }

    if (take_snapshot) {
        plater.take_snapshot(_L("Renumber virtual extruders"));
    }

    for (ModelObject* object : model.objects) {
        if (!object) {
            continue;
        }

        if (object->config.has("extruder")) {
            auto it = remap.find(static_cast<unsigned int>(object->config.extruder()));
            if (it != remap.end()) {
                object->config.set_key_value("extruder", new ConfigOptionInt(int(it->second)));
            }
        }
        for (ModelVolume* volume : object->volumes) {
            if (!volume) {
                continue;
            }
            if (volume->config.has("extruder")) {
                auto it = remap.find(static_cast<unsigned int>(volume->config.extruder()));
                if (it != remap.end()) {
                    volume->config.set_key_value("extruder", new ConfigOptionInt(int(it->second)));
                }
            }

            if (volume->is_mm_painted()) {
                bool needs = false;
                const std::vector<bool>& used =
                    volume->mm_segmentation_facets.get_data().used_states;
                for (const auto& [old_id, new_id] : remap) {
                    if (old_id < used.size() && used[old_id]) {
                        needs = true;
                        break;
                    }
                }

                if (needs) {
                    TriangleSelector selector(volume->mesh());
                    selector.deserialize(volume->mm_segmentation_facets.get_data(), false);
                    std::map<TriangleStateType, TriangleStateType> state_remap;
                    for (const auto& [old_id, new_id] : remap) {
                        state_remap[TriangleStateType(old_id)] = TriangleStateType(new_id);
                    }

                    selector.remap_states(state_remap);
                    volume->mm_segmentation_facets.set(selector);
                }
            }
        }
    }
    return true;
}

class ObjectInfo : public wxStaticBoxSizer
{
    std::string m_warning_icon_name{ "exclamation" };
public:
    ObjectInfo(wxWindow *parent);

    wxStaticBitmap *manifold_warning_icon;
    wxStaticBitmap *info_icon;
    wxStaticText *info_size;
    wxStaticText *info_volume;
    wxStaticText *info_facets;
    wxStaticText *info_manifold;

    wxStaticText *label_volume;
    std::vector<wxStaticText *> sla_hidden_items;

    bool        showing_manifold_warning_icon;
    void        show_sizer(bool show);
    void        update_warning_icon(const std::string& warning_icon_name);
};

ObjectInfo::ObjectInfo(wxWindow *parent) :
    wxStaticBoxSizer(new wxStaticBox(parent, wxID_ANY, _L("Info")), wxVERTICAL)
{
    GetStaticBox()->SetFont(wxGetApp().bold_font());
    wxGetApp().UpdateDarkUI(GetStaticBox());

    auto *grid_sizer = new wxFlexGridSizer(4, 5, 15);
    grid_sizer->SetFlexibleDirection(wxHORIZONTAL);

    auto init_info_label = [parent, grid_sizer](wxStaticText **info_label, wxString text_label, wxSizer* sizer_with_icon=nullptr) {
        auto *text = new wxStaticText(parent, wxID_ANY, text_label + ":");
        text->SetFont(wxGetApp().small_font());
        *info_label = new wxStaticText(parent, wxID_ANY, "");
        (*info_label)->SetFont(wxGetApp().small_font());
        grid_sizer->Add(text, 0);
        if (sizer_with_icon) {
            sizer_with_icon->Insert(0, *info_label, 0);
            grid_sizer->Add(sizer_with_icon, 0, wxEXPAND);
        }
        else
            grid_sizer->Add(*info_label, 0);
        return text;
    };

    init_info_label(&info_size, _L("Size"));

    info_icon = new wxStaticBitmap(parent, wxID_ANY, *get_bmp_bundle("info"));
    info_icon->SetToolTip(_L("For a multipart object, this value isn't accurate.\n"
                             "It doesn't take account of intersections and negative volumes."));
    auto* volume_info_sizer = new wxBoxSizer(wxHORIZONTAL);
    volume_info_sizer->Add(info_icon, 0, wxLEFT, 10);
    label_volume = init_info_label(&info_volume, _L("Volume"), volume_info_sizer);

    init_info_label(&info_facets, _L("Facets"));
    Add(grid_sizer, 0, wxEXPAND);

    info_manifold = new wxStaticText(parent, wxID_ANY, "");
    info_manifold->SetFont(wxGetApp().small_font());
    manifold_warning_icon = new wxStaticBitmap(parent, wxID_ANY, *get_bmp_bundle(m_warning_icon_name));
    auto *sizer_manifold = new wxBoxSizer(wxHORIZONTAL);
    sizer_manifold->Add(manifold_warning_icon, 0, wxLEFT, 2);
    sizer_manifold->Add(info_manifold, 0, wxLEFT, 2);
    Add(sizer_manifold, 0, wxEXPAND | wxTOP, 4);

    sla_hidden_items = { label_volume, info_volume, };

    // Fixes layout issues on plater, short BitmapComboBoxes with some Windows scaling, see GH issue #7414.
    this->Show(false);
}

void ObjectInfo::show_sizer(bool show)
{
    Show(show);
    if (show)
        manifold_warning_icon->Show(showing_manifold_warning_icon && show);
}

void ObjectInfo::update_warning_icon(const std::string& warning_icon_name)
{
    if ((showing_manifold_warning_icon = !warning_icon_name.empty())) {
        m_warning_icon_name = warning_icon_name;
        manifold_warning_icon->SetBitmap(*get_bmp_bundle(m_warning_icon_name));
    }
}


// Note: SlicedInfoIdxs are used in code as indexes, so enum is preferred here than enum class
enum SlicedInfoIdx
{
    siFilament_g,
    siFilament_m,
    siFilament_mm3,
    siMaterial_unit,
    siCost,
    siEstimatedTime,
    siWTNumberOfToolchanges,

    siCount
};

class SlicedInfo : public wxStaticBoxSizer
{
public:
    SlicedInfo(wxWindow *parent);
    void SetTextAndShow(SlicedInfoIdx idx, const wxString& text, const wxString& new_label="");

private:
    std::vector<std::pair<wxStaticText*, wxStaticText*>> info_vec;
};

SlicedInfo::SlicedInfo(wxWindow *parent) :
    wxStaticBoxSizer(new wxStaticBox(parent, wxID_ANY, _L("Sliced Info")), wxVERTICAL)
{
    GetStaticBox()->SetFont(wxGetApp().bold_font());
    wxGetApp().UpdateDarkUI(GetStaticBox());

    auto *grid_sizer = new wxFlexGridSizer(2, 5, 15);
    grid_sizer->SetFlexibleDirection(wxVERTICAL);

    info_vec.reserve(siCount);

    auto init_info_label = [this, parent, grid_sizer](wxString text_label) {
        auto *text = new wxStaticText(parent, wxID_ANY, text_label);
        text->SetFont(wxGetApp().small_font());
        auto info_label = new wxStaticText(parent, wxID_ANY, "N/A");
        info_label->SetFont(wxGetApp().small_font());
        grid_sizer->Add(text, 0);
        grid_sizer->Add(info_label, 0);
        info_vec.push_back(std::pair<wxStaticText*, wxStaticText*>(text, info_label));
    };

    init_info_label(_L("Used Filament (g)"));
    init_info_label(_L("Used Filament (m)"));
    init_info_label(_L("Used Filament (mm³)"));
    init_info_label(_L("Used Material (unit)"));
    init_info_label(_L("Cost (money)"));
    init_info_label(_L("Estimated printing time"));
    init_info_label(_L("Number of tool changes"));

    Add(grid_sizer, 0, wxEXPAND);
    this->Show(false);
}

void SlicedInfo::SetTextAndShow(SlicedInfoIdx idx, const wxString& text, const wxString& new_label/*=""*/)
{
    const bool show = text != "N/A";
    if (show)
        info_vec[idx].second->SetLabelText(text);
    if (!new_label.IsEmpty())
        info_vec[idx].first->SetLabelText(new_label);
    info_vec[idx].first->Show(show);
    info_vec[idx].second->Show(show);
}

namespace {
RecipeHighlightState s_recipe_highlight;

void set_recipe_tree_highlight(const RecipeHighlightState &state)
{
    s_recipe_highlight = state;
}
} // namespace

RecipeHighlightState get_recipe_tree_highlight()
{
    return s_recipe_highlight;
}

class FeatureTreePanel : public wxStaticBoxSizer
{
    static wxString step_label(const MeshEditRecipe::Step &s)
    {
        using MeshEditRecipe::StepKind;
        if (s.kind == StepKind::ExplicitEdges || s.kind == StepKind::BedBottomFinish) {
            const wxString op = s.edge_operation == MeshEdgeFinish::Operation::Chamfer ? _L("Chamfer") : _L("Fillet");
            if (s.kind == StepKind::BedBottomFinish)
                return wxString::Format(_L("Bed %s (%.3f mm)"), op, s.finish_size);
            return wxString::Format(_L("%s, %d edge(s), %.3f mm"), op, int(s.edge_targets.size()), s.finish_size);
        }
        if (s.kind == StepKind::MoveHoles)
            return wxString::Format(_L("Move Hole") + " (%d) %.3f mm", int(s.hole_targets.size()), s.local_displacement.norm());
        if (s.kind == StepKind::ResizeHoles && !s.hole_targets.empty()) {
            const auto &h = s.hole_targets.front();
            if (!h.after_diameters.empty()) {
                const wxString op = _L("Resize Hole") + wxString::Format(" (%d) ", int(s.hole_targets.size()));
                if (s.diameter_mode == MeshFaceEdit::DiameterEditMode::DeltaOffset && !h.before_diameters.empty())
                    return op + wxString::Format("%+.3f mm", h.after_diameters.front() - h.before_diameters.front());
                return op + wxString::Format(L"\u00D8%.3f mm", h.after_diameters.front());
            }
        }
        if (s.kind == StepKind::FaceEdit) {
            using MeshFaceEdit::Operation;
            switch (s.face_operation) {
            case Operation::Offset: return _L("Offset Face") + wxString::Format(" %.3f mm", s.value);
            case Operation::Align: return _L("Align to Face") + wxString::Format(" %.3f mm", s.value);
            case Operation::Rotate: return _L("Rotate Face") + wxString::Format(L" %.3f\u00B0", s.value);
            case Operation::Translate: return _L("Translate Feature") + wxString::Format(" %.3f mm", s.value);
            default: break;
            }
        }
        return from_u8(s.summary);
    }

    struct RebuildOutput {
        bool                                         cancelled = false;
        std::shared_ptr<const TriangleMesh>          mesh;
        std::shared_ptr<const TriangleMesh>          hull;
        std::shared_ptr<StepTopology>                step_topology;
        std::vector<MeshEditRecipe::Step>            updated_steps;
        MeshEditRecipe::ReplayResult                 replay_res;
    };

    struct PendingJob {
        int       obj_idx    = -1;
        int       vol_idx    = -1;
        uint64_t  volume_uid = 0;
        wxString  action_label;
        bool      editing = false;
        int       inst_idx = -1;
        Transform3d pose = Transform3d::Identity();
        std::string recipe;
        size_t total = 0;
        size_t displayed = 0;
    };

    wxWindow*        m_parent_panel   { nullptr };
    Plater*          m_plater         { nullptr };
    wxStaticText*    m_root_label     { nullptr };
    wxScrolledWindow* m_steps_scroll  { nullptr };
    wxBoxSizer*      m_steps_sizer    { nullptr };
    wxPanel*         m_rebuild_bar    { nullptr };
    wxStaticText*    m_rebuild_label  { nullptr };
    wxButton*        m_cancel_btn     { nullptr };
    wxButton*        m_clear_btn      { nullptr };
    wxTimer          m_poll_timer;

    std::shared_ptr<std::atomic_bool> m_cancel_flag;
    std::future<RebuildOutput>        m_worker;
    std::shared_ptr<MeshEditRecipe::FeatureTreeReplay> m_replay = std::make_shared<MeshEditRecipe::FeatureTreeReplay>();
    PendingJob                        m_job;
    std::string                       m_last_sig;

    // Cache lazy fingerprint & mtime for unmodified volumes (keyed by volume_uid + facet/vert count + source path).
    uint64_t    m_fp_uid      = 0;
    size_t      m_fp_verts    = 0;
    size_t      m_fp_facets   = 0;
    std::string m_fp_path;
    std::weak_ptr<const indexed_triangle_set> m_bounds_base;
    Vec3d m_base_size = Vec3d::Zero();
    std::string m_fp_hash;
    int64_t     m_fp_mtime    = 0;

    static wxColour status_color(MeshEditRecipe::TargetStatus st)
    {
        switch (st) {
        case MeshEditRecipe::TargetStatus::Applied:             return wxColour(64, 180, 96);
        case MeshEditRecipe::TargetStatus::AlreadySatisfied:    return wxColour(56, 178, 172);
        case MeshEditRecipe::TargetStatus::Suppressed:          return wxColour(140, 146, 156);
        case MeshEditRecipe::TargetStatus::SkippedMissing:
        case MeshEditRecipe::TargetStatus::SkippedSpecChanged:
        case MeshEditRecipe::TargetStatus::SkippedAmbiguous:    return wxColour(230, 158, 36);
        case MeshEditRecipe::TargetStatus::BlockedByDependency:
        case MeshEditRecipe::TargetStatus::FailedGeometry:      return wxColour(225, 82, 65);
        }
        return wxColour(160, 160, 160);
    }

    void clear_highlight()
    {
        if (s_recipe_highlight.step_id != 0) {
            set_recipe_tree_highlight({});
            if (m_plater && m_plater->canvas3D()) {
                m_plater->canvas3D()->set_as_dirty();
                m_plater->canvas3D()->request_extra_frame();
            }
        }
    }

    void set_highlight(int obj_idx, int inst_idx, uint64_t vol_uid, uint32_t step_id)
    {
        if (s_recipe_highlight.object_idx == obj_idx &&
            s_recipe_highlight.inst_idx == inst_idx &&
            s_recipe_highlight.volume_uid == vol_uid &&
            s_recipe_highlight.step_id == step_id)
            return;
        set_recipe_tree_highlight({obj_idx, inst_idx, vol_uid, step_id});
        if (m_plater && m_plater->canvas3D()) {
            m_plater->canvas3D()->set_as_dirty();
            m_plater->canvas3D()->request_extra_frame();
        }
    }

    int resolve_selected_volume_idx(const Selection &selection, const ModelObjectPtrs &objects, int obj_idx, int inst_idx) const
    {
        if (obj_idx < 0 || obj_idx >= int(objects.size()) || inst_idx < 0 ||
            inst_idx >= int(objects[obj_idx]->instances.size()) || objects[obj_idx]->volumes.empty())
            return -1;
        if (selection.is_single_volume()) {
            std::vector<int> obj_idxs, vol_idxs;
            wxGetApp().obj_list()->get_selection_indexes(obj_idxs, vol_idxs);
            if (vol_idxs.size() == 1 && vol_idxs[0] >= 0 && vol_idxs[0] < int(objects[obj_idx]->volumes.size()))
                return vol_idxs[0];
        } else if (selection.is_single_full_instance() && objects[obj_idx]->volumes.size() == 1) {
            return 0;
        }
        return -1;
    }

    void edit_step(int obj_idx, int vol_idx, int inst_idx, uint64_t uid, uint32_t id)
    {
        if (!m_plater || m_worker.valid())
            return;
        const auto &objects = m_plater->model().objects;
        if (obj_idx < 0 || obj_idx >= int(objects.size()) || vol_idx < 0 || vol_idx >= int(objects[obj_idx]->volumes.size()))
            return;
        const ModelVolume *v = objects[obj_idx]->volumes[vol_idx];
        if (v->id().id != uid || !v->edit_recipe.has_base_snapshot())
            return;
        auto steps = v->edit_recipe.steps;
        auto it = std::find_if(steps.begin(), steps.end(), [id](const auto &s) { return s.step_id == id; });
        if (it == steps.end() || it->suppressed)
            return;

        using MeshEditRecipe::StepKind;
        using MeshFaceEdit::Operation;
        wxDialog dlg(m_parent_panel, wxID_ANY, _L("Edit feature parameters"));
        auto *box = new wxBoxSizer(wxVERTICAL);
        box->Add(new wxStaticText(&dlg, wxID_ANY, step_label(*it)), 0, wxALL, 10);
        auto *grid = new wxFlexGridSizer(2, 6, 10);
        std::vector<wxTextCtrl*> inputs;
        std::vector<double> values;
        const auto field = [&](const wxString &label, double value) {
            grid->Add(new wxStaticText(&dlg, wxID_ANY, label), 0, wxALIGN_CENTER_VERTICAL);
            auto *input = new wxTextCtrl(&dlg, wxID_ANY, wxString::Format("%.12g", value));
            inputs.push_back(input);
            values.push_back(value);
            grid->Add(input, 1, wxEXPAND);
        };
        if (it->kind == StepKind::ResizeHoles) {
            if (it->hole_targets.empty()) return;
            const auto &h = it->hole_targets.front();
            const bool delta = it->diameter_mode == MeshFaceEdit::DiameterEditMode::DeltaOffset;
            const auto &dims = delta ? h.stage_deltas : h.after_diameters;
            for (size_t k = 0; k < dims.size(); ++k)
                field(wxString::Format(delta ? L"%d. \u0394\u00D8 (mm)" : L"%d. \u00D8 (mm)", int(k + 1)), dims[k]);
        } else if (it->kind == StepKind::MoveHoles) {
            for (int k = 0; k < 3; ++k)
                field(_L("Local displacement") + wxString::Format(" %c (mm)", "XYZ"[k]), it->local_displacement[k]);
        } else if (it->kind == StepKind::FaceEdit) {
            const bool rotate = it->face_operation == Operation::Rotate;
            field(rotate ? _L("Angle") + L" (\u00B0)" :
                (it->face_operation == Operation::Align ? _L("Target distance") : _L("Displacement")) + " (mm)", it->value);
            if (it->face_operation == Operation::Translate)
                field(_L("Feature rotation (degrees)"), it->feature_angle);
        } else {
            field(it->edge_operation == MeshEdgeFinish::Operation::Chamfer ? _L("Setback (mm)") : _L("Radius (mm)"), it->finish_size);
        }
        if (inputs.empty()) return;
        box->Add(grid, 0, wxALL | wxEXPAND, 10);
        box->Add(dlg.CreateSeparatedButtonSizer(wxOK | wxCANCEL), 0, wxALL | wxEXPAND, 10);
        dlg.SetSizerAndFit(box);
        inputs.front()->SetFocus();
        inputs.front()->SelectAll();
        while (dlg.ShowModal() == wxID_OK) {
            auto candidate = *it;
            bool valid = true, changed = false;
            for (size_t k = 0; k < inputs.size(); ++k) {
                double number;
                if (!inputs[k]->GetValue().ToDouble(&number) || !std::isfinite(number)) {
                    valid = false;
                    break;
                }
                if (std::abs(number - values[k]) <= 1.e-10 * std::max(1., std::abs(values[k])))
                    continue;
                changed = true;
                if (!MeshEditRecipe::edit_parameter(candidate, k, number)) {
                    valid = false;
                    break;
                }
            }
            if (!valid) {
                MessageDialog(m_parent_panel, _L("Invalid feature parameter."), _L("Error"), wxOK | wxICON_ERROR).ShowModal();
                continue;
            }
            if (!changed || obj_idx >= int(objects.size()) || vol_idx >= int(objects[obj_idx]->volumes.size()) ||
                objects[obj_idx]->volumes[vol_idx]->id().id != uid)
                return;
            *it = std::move(candidate);
            start_rebuild(obj_idx, vol_idx, inst_idx, id, std::move(steps), _L("Edit feature parameters"), true);
            return;
        }
    }

    void start_rebuild(int obj_idx, int vol_idx, int inst_idx, uint32_t step_id, std::vector<MeshEditRecipe::Step> next_steps, const wxString &action_label, bool editing = false)
    {
        if (!m_plater || m_worker.valid())
            return;
        const auto &objects = m_plater->model().objects;
        if (obj_idx < 0 || obj_idx >= int(objects.size()))
            return;
        const ModelObject *obj = objects[obj_idx];
        if (vol_idx < 0 || vol_idx >= int(obj->volumes.size()))
            return;
        const ModelVolume *vol = obj->volumes[vol_idx];
        if (!vol->edit_recipe.has_base_snapshot())
            return;

        const Transform3d world_pose = (inst_idx >= 0 && inst_idx < int(obj->instances.size()))
            ? (obj->instances[inst_idx]->get_matrix() * vol->get_matrix())
            : vol->get_matrix();

        auto base_mesh = vol->edit_recipe.base_mesh;
        auto base_topo = vol->edit_recipe.base_step_topology;

        m_job = PendingJob{obj_idx, vol_idx, vol->id().id, action_label, editing, inst_idx, world_pose, vol->edit_recipe.encode_3mf(), next_steps.size()};
        m_replay->progress.store(0);
        m_cancel_flag = std::make_shared<std::atomic_bool>(false);
        auto stop = m_cancel_flag;

        const auto &old_steps = vol->edit_recipe.steps;
        const size_t changed = std::find_if(old_steps.begin(), old_steps.end(),
            [step_id](const auto &s) { return s.step_id == step_id; }) - old_steps.begin();
        if (changed == old_steps.size())
            return;
        m_worker = std::async(std::launch::async, [cache = m_replay, editing, changed, base_mesh, base_topo, world_pose, steps = std::move(next_steps), stop]() mutable {
            RebuildOutput out;
            try {
                out.replay_res = cache->run(base_mesh, base_topo, world_pose, steps, changed,
                    [stop]() { return stop->load(); }, editing ? &steps.at(changed) : nullptr);
                out.cancelled = out.replay_res.cancelled || stop->load() || (editing && (out.replay_res.has_issues ||
                    out.replay_res.reports.at(changed).overall_status != MeshEditRecipe::TargetStatus::Applied));
                if (!out.cancelled) {
                    out.updated_steps = std::move(steps);
                    MeshEditRecipe::sync_step_statuses(out.updated_steps, out.replay_res);
                    out.step_topology = out.replay_res.step_topology;
                    out.mesh = std::make_shared<const TriangleMesh>(std::move(out.replay_res.mesh));
                    if (!stop->load()) {
                        auto hull = std::make_shared<const TriangleMesh>(out.mesh->convex_hull_3d());
                        if (!hull->empty())
                            out.hull = std::move(hull);
                    }
                    out.cancelled = stop->load() || !out.hull;
                }
            } catch (const std::exception &) {
                out.cancelled = true;
            }
            return out;
        });

        m_rebuild_label->SetLabel(_L("Rebuilding Feature Tree..."));
        m_cancel_btn->Enable();
        m_steps_scroll->Disable();
        m_clear_btn->Disable();
        m_rebuild_bar->Show(true);
        m_parent_panel->Layout();
        m_parent_panel->Refresh();
        m_poll_timer.Start(20);
    }

    void on_poll_timer(wxTimerEvent &)
    {
        using namespace std::chrono_literals;
        if (!m_worker.valid()) {
            m_poll_timer.Stop();
            m_rebuild_bar->Show(false);
            return;
        }
        if (m_worker.wait_for(0ms) != std::future_status::ready) {
            const size_t current = m_replay->progress.load();
            if (current && current != m_job.displayed) {
                m_job.displayed = current;
                m_rebuild_label->SetLabel(_L("Rebuilding Feature Tree...") +
                    wxString::Format("  %d / %d", int(current), int(m_job.total)));
                m_rebuild_bar->Layout();
            }
            return;
        }

        m_poll_timer.Stop();
        RebuildOutput out = m_worker.get();
        m_steps_scroll->Enable();
        m_clear_btn->Enable();
        const bool user_cancelled = m_cancel_flag && m_cancel_flag->load();
        const bool was_cancelled = out.cancelled || user_cancelled;
        m_cancel_flag.reset();
        m_rebuild_bar->Show(false);

        if (m_job.editing && was_cancelled && !user_cancelled) {
            wxString message = _L("Rebuild failed. Original model retained.");
            for (const auto &rep : out.replay_res.reports) {
                if (rep.overall_status == MeshEditRecipe::TargetStatus::Suppressed ||
                    (rep.overall_status == MeshEditRecipe::TargetStatus::Applied && rep.reason.empty()))
                    continue;
                message += wxString::Format("\n#%u ", rep.step_id) + _L(MeshEditRecipe::target_status_label(rep.overall_status));
                if (!rep.reason.empty()) message += "\n" + from_u8(rep.reason);
                break;
            }
            MessageDialog(m_parent_panel, message, _L("Edit feature parameters"), wxOK | wxICON_WARNING).ShowModal();
        }
        if (!was_cancelled && out.mesh && out.hull && m_plater) {
            auto &objects = m_plater->model().objects;
            if (m_job.obj_idx >= 0 && m_job.obj_idx < int(objects.size())) {
                ModelObject *obj = objects[m_job.obj_idx];
                if (m_job.vol_idx >= 0 && m_job.vol_idx < int(obj->volumes.size()) &&
                    obj->volumes[m_job.vol_idx]->id().id == m_job.volume_uid &&
                    m_job.inst_idx >= 0 && m_job.inst_idx < int(obj->instances.size()) &&
                    (obj->instances[m_job.inst_idx]->get_matrix() * obj->volumes[m_job.vol_idx]->get_matrix()).matrix() == m_job.pose.matrix() &&
                    obj->volumes[m_job.vol_idx]->edit_recipe.encode_3mf() == m_job.recipe) {
                    Plater::TakeSnapshot snapshot(m_plater, m_job.action_label);
                    obj = m_plater->model().objects[m_job.obj_idx];
                    ModelVolume *vol = obj->volumes[m_job.vol_idx];
                    const uint64_t old_uid = vol->id().id;
                    const std::vector<MeshEditRecipe::Step> old_steps = vol->edit_recipe.steps;
                    vol->set_mesh_and_convex_hull(std::move(out.mesh), std::move(out.hull));
                    vol->set_step_topology(std::move(out.step_topology));
                    if (out.updated_steps.empty())
                        vol->edit_recipe.clear();
                    else
                        vol->edit_recipe.steps = std::move(out.updated_steps);
                    vol->discard_splittable();
                    vol->set_new_unique_id();
                    if (!vol->hole_map.empty()) {
                        std::vector<MeshFaceEdit::EditedHoleMap> edited_hints;
                        for (auto it = old_steps.rbegin(); it != old_steps.rend(); ++it) {
                            const MeshEditRecipe::Step &old_s = *it;
                            if (old_s.kind == MeshEditRecipe::StepKind::MoveHoles &&
                                !old_s.suppressed &&
                                old_s.last_status == MeshEditRecipe::TargetStatus::Applied) {
                                for (auto ht_it = old_s.hole_targets.rbegin(); ht_it != old_s.hole_targets.rend(); ++ht_it) {
                                    const MeshEditRecipe::HoleTargetSpec &ht = *ht_it;
                                    if ((ht.expected_after_center - ht.local_center).norm() > 1e-4) {
                                        MeshFaceEdit::EditedHoleMap rev;
                                        rev.old_center    = ht.expected_after_center;
                                        rev.new_center    = ht.local_center;
                                        rev.old_axis      = ht.local_axis;
                                        rev.new_axis      = ht.local_axis;
                                        rev.old_diameters = ht.after_diameters;
                                        rev.new_diameters = ht.before_diameters;
                                        edited_hints.push_back(std::move(rev));
                                    }
                                }
                            }
                        }
                        edited_hints.insert(edited_hints.end(),
                            out.replay_res.edited_holes.begin(), out.replay_res.edited_holes.end());
                        Eigen::Matrix3d effective_linear = vol->get_matrix_no_offset().linear();
                        if (m_job.inst_idx >= 0 && m_job.inst_idx < int(obj->instances.size()))
                            effective_linear = (obj->instances[m_job.inst_idx]->get_matrix_no_offset() * vol->get_matrix_no_offset()).linear();
                        const auto cur_topo = vol->valid_step_topology();
                        const EngineeringDatum::VolumeDatum eff_datum =
                            EngineeringDatum::effective_datum(vol->engineering_datum, vol->mesh().its);
                        const std::vector<HoleTable::HoleEntry> detected = HoleTable::extract_hole_entries(
                            vol->mesh().its, effective_linear, eff_datum, cur_topo.get());
                        const uint64_t mesh_sig = ViewTransparency::mesh_signature(vol->mesh().its);
                        const uint64_t step_sig = (cur_topo && cur_topo->matches_mesh(vol->mesh().its))
                            ? cur_topo->mesh_topology_sig : 0;
                        HoleTable::reconcile_hole_map(
                            vol->hole_map, detected, mesh_sig ^ step_sig, edited_hints, /*force=*/true);
                    }
                    if (!obj->pinned_measurements.empty()) {
                        PinnedMeasure::rebind_items_after_mesh_change(
                            obj->pinned_measurements, old_uid, vol->mesh().its, vol->get_matrix().linear());
                        const uint64_t new_uid = vol->id().id;
                        for (PinnedMeasure::Item &item : obj->pinned_measurements) {
                            if (item.first.volume_uid == old_uid)
                                item.first.volume_uid = new_uid;
                            if (item.uses_second_anchor() && item.second.volume_uid == old_uid)
                                item.second.volume_uid = new_uid;
                        }
                    }
                    obj->invalidate_bounding_box();
                    m_plater->changed_mesh(m_job.obj_idx);
                    wxGetApp().obj_list()->update_info_items(m_job.obj_idx);
                    wxGetApp().obj_list()->update_item_error_icon(m_job.obj_idx, -1);
                }
            }
        }
        clear_highlight();
        m_last_sig.clear();
        refresh();
    }

public:
    FeatureTreePanel(wxWindow *parent, Plater *plater)
        : wxStaticBoxSizer(new wxStaticBox(parent, wxID_ANY, _L("Feature Tree")), wxVERTICAL)
        , m_parent_panel(parent)
        , m_plater(plater)
    {
        GetStaticBox()->SetFont(wxGetApp().bold_font());
        wxGetApp().UpdateDarkUI(GetStaticBox());

        m_root_label = new wxStaticText(parent, wxID_ANY, "", wxDefaultPosition, wxDefaultSize, wxST_ELLIPSIZE_MIDDLE);
        m_root_label->SetFont(wxGetApp().small_font().Bold());
        Add(m_root_label, 0, wxEXPAND | wxLEFT | wxRIGHT | wxTOP, 4);

        m_steps_scroll = new wxScrolledWindow(parent, wxID_ANY, wxDefaultPosition, wxSize(-1, 32), wxVSCROLL | wxTAB_TRAVERSAL);
        m_steps_scroll->SetScrollRate(0, 8);
        wxGetApp().UpdateDarkUI(m_steps_scroll);
        m_steps_scroll->Bind(wxEVT_LEAVE_WINDOW, [this](wxMouseEvent &e) {
            if (!m_steps_scroll->GetScreenRect().Contains(wxGetMousePosition()))
                clear_highlight();
            e.Skip();
        });
        m_steps_sizer = new wxBoxSizer(wxVERTICAL);
        m_steps_scroll->SetSizer(m_steps_sizer);
        Add(m_steps_scroll, 0, wxEXPAND | wxALL, 2);

        m_rebuild_bar = new wxPanel(parent, wxID_ANY);
        wxGetApp().UpdateDarkUI(m_rebuild_bar);
        auto *rb_sizer = new wxBoxSizer(wxHORIZONTAL);
        m_rebuild_label = new wxStaticText(m_rebuild_bar, wxID_ANY, _L("Rebuilding Feature Tree..."));
        m_rebuild_label->SetFont(wxGetApp().small_font());
        m_cancel_btn = new wxButton(m_rebuild_bar, wxID_ANY, _L("Cancel"), wxDefaultPosition, wxDefaultSize, wxBU_EXACTFIT);
        m_cancel_btn->SetFont(wxGetApp().small_font());
        m_cancel_btn->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) {
            if (m_cancel_flag)
                m_cancel_flag->store(true);
            m_cancel_btn->Disable();
            m_rebuild_label->SetLabel(_L("Cancelling..."));
            m_rebuild_bar->Layout();
        });
        rb_sizer->Add(m_rebuild_label, 1, wxALIGN_CENTER_VERTICAL | wxRIGHT, 4);
        rb_sizer->Add(m_cancel_btn, 0, wxALIGN_CENTER_VERTICAL);
        m_rebuild_bar->SetSizer(rb_sizer);
        m_rebuild_bar->Hide();
        Add(m_rebuild_bar, 0, wxEXPAND | wxLEFT | wxRIGHT | wxBOTTOM, 4);

        m_clear_btn = new wxButton(parent, wxID_ANY, _L("Clear recipe"), wxDefaultPosition, wxDefaultSize, wxBU_EXACTFIT);
        m_clear_btn->SetFont(wxGetApp().small_font());
        m_clear_btn->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) {
            if (!m_plater || m_worker.valid())
                return;
            Selection &sel = m_plater->canvas3D()->get_selection();
            const ModelObjectPtrs &objects = m_plater->model().objects;
            const int obj_idx  = sel.get_object_idx();
            const int inst_idx = sel.get_instance_idx();
            const int vol_idx  = resolve_selected_volume_idx(sel, objects, obj_idx, inst_idx);
            if (vol_idx < 0)
                return;
            Plater::TakeSnapshot snapshot(m_plater, _L("Clear edit recipe"));
            m_plater->model().objects[obj_idx]->volumes[vol_idx]->edit_recipe.clear();
            clear_highlight();
            m_last_sig.clear();
            refresh();
        });
        m_clear_btn->Hide();
        Add(m_clear_btn, 0, wxALIGN_RIGHT | wxRIGHT | wxBOTTOM, 4);

        m_poll_timer.Bind(wxEVT_TIMER, &FeatureTreePanel::on_poll_timer, this);
        this->Show(false);
    }

    void shutdown()
    {
        m_poll_timer.Stop();
        if (m_cancel_flag)
            m_cancel_flag->store(true);
        if (m_worker.valid())
            m_worker.wait();
        clear_highlight();
    }

    void msw_rescale()
    {
        m_last_sig.clear();
        refresh();
    }

    void sys_color_changed()
    {
        wxGetApp().UpdateDarkUI(GetStaticBox());
        wxGetApp().UpdateDarkUI(m_steps_scroll);
        wxGetApp().UpdateDarkUI(m_rebuild_bar);
        wxGetApp().UpdateDarkUI(m_cancel_btn, true);
        wxGetApp().UpdateDarkUI(m_clear_btn, true);
        m_last_sig.clear();
        refresh();
    }

    void refresh()
    {
        if (!m_plater || !m_plater->canvas3D())
            return;
        if (m_plater->printer_technology() != ptFFF) {
            if (IsShown(size_t(0))) {
                Show(false);
                m_last_sig.clear();
                clear_highlight();
            }
            return;
        }
        Selection &selection = m_plater->canvas3D()->get_selection();
        const ModelObjectPtrs &objects = m_plater->model().objects;
        const int obj_idx  = selection.get_object_idx();
        const int inst_idx = selection.get_instance_idx();
        const int vol_idx  = resolve_selected_volume_idx(selection, objects, obj_idx, inst_idx);

        if (vol_idx < 0) {
            if (IsShown(size_t(0))) {
                Show(false);
                m_last_sig.clear();
                clear_highlight();
                m_parent_panel->Layout();
            }
            return;
        }

        const ModelObject *obj = objects[obj_idx];
        const ModelVolume *vol = obj->volumes[vol_idx];
        if (!vol->is_model_part() || vol->is_text() || vol->is_svg()) {
            if (IsShown(size_t(0))) {
                Show(false);
                m_last_sig.clear();
                clear_highlight();
                m_parent_panel->Layout();
            }
            return;
        }

        const auto &recipe = vol->edit_recipe;
        const bool rebuilding = m_worker.valid();
        const uint64_t vol_uid = vol->id().id;
        const std::string src_path = !recipe.source_input_file.empty() ? recipe.source_input_file : vol->source.input_file;
        std::string fp = recipe.source_fingerprint;
        int64_t mtime = recipe.source_mtime_sec;
        if (fp.empty()) {
            const auto &its = recipe.has_base_snapshot() ? *recipe.base_mesh : vol->mesh().its;
            if (m_fp_uid != vol_uid || m_fp_verts != its.vertices.size() || m_fp_facets != its.indices.size() || m_fp_path != src_path) {
                m_fp_uid    = vol_uid;
                m_fp_verts  = its.vertices.size();
                m_fp_facets = its.indices.size();
                m_fp_path   = src_path;
                m_fp_hash   = MeshEditRecipe::compute_mesh_fingerprint(its);
                m_fp_mtime  = MeshEditRecipe::query_file_mtime_sec(src_path);
            }
            fp = m_fp_hash;
            if (mtime <= 0)
                mtime = m_fp_mtime;
        } else if (mtime <= 0 && !src_path.empty()) {
            mtime = MeshEditRecipe::query_file_mtime_sec(src_path);
        }

        const bool has_topology = vol->has_valid_step_topology();
        std::string fmt = !recipe.source_format.empty()
            ? recipe.source_format
            : MeshEditRecipe::detect_source_format(src_path, has_topology);
        std::string display_file;
        if (!src_path.empty()) {
            try { display_file = std::filesystem::u8path(src_path).filename().u8string(); } catch (...) {}
        }
        if (display_file.empty())
            display_file = !recipe.source_volume_name.empty() ? recipe.source_volume_name : vol->name;

        std::ostringstream sig;
        sig << obj_idx << '|' << vol_idx << '|' << inst_idx << '|' << vol_uid << '|'
            << display_file << '|' << fmt << '|' << mtime << '|' << fp << '|'
            << (has_topology ? 1 : 0) << '|'
            << (recipe.has_base_snapshot() ? 1 : 0) << '|'
            << recipe.steps.size();
        for (const auto &s : recipe.steps)
            sig << ';' << s.step_id << ',' << (s.suppressed ? 1 : 0) << ',' << int(s.last_status) << ',' << s.summary << ',' << s.last_reason;
        const std::string cur_sig = sig.str();
        if (cur_sig == m_last_sig && IsShown(size_t(0)))
            return;
        m_last_sig = cur_sig;

        wxWindowUpdateLocker locker(m_parent_panel);

        // Root node: [STEP/STL] filename · MM-DD HH:MM · #fingerprint
        const std::string short_time = MeshEditRecipe::format_mtime_short(mtime);
        std::string root_text = "[" + fmt + "] " + display_file;
        if (!short_time.empty())
            root_text += " · " + short_time;
        if (!fp.empty())
            root_text += " · #" + fp;
        m_root_label->SetLabelText(from_u8(root_text));

        const auto &base_its = recipe.has_base_snapshot() ? *recipe.base_mesh : vol->mesh().its;
        if (!recipe.base_mesh || m_bounds_base.lock() != recipe.base_mesh) {
            Eigen::AlignedBox3d bounds;
            for (const auto &v : base_its.vertices)
                bounds.extend(v.cast<double>());
            m_base_size = bounds.isEmpty() ? Vec3d(Vec3d::Zero()) : Vec3d(bounds.sizes());
            m_bounds_base = recipe.base_mesh;
        }
        const Vec3d &bsz = m_base_size;
        wxString root_tip = from_u8(src_path.empty() ? display_file : src_path);
        const std::string full_time = MeshEditRecipe::format_mtime_full(mtime);
        if (!full_time.empty())
            root_tip += "\n" + _L("Modified") + ": " + from_u8(full_time);
        if (!fp.empty())
            root_tip += "\n" + _L("Fingerprint") + ": #" + from_u8(fp);
        root_tip += "\n" + _L("Base mesh") + ": " +
            wxString::Format("%.2f x %.2f x %.2f mm (%d ", bsz.x(), bsz.y(), bsz.z(), int(base_its.indices.size())) +
            _L("facets") + ")";
        if (has_topology)
            root_tip += "\n" + _L("STEP exact topology active");
        m_root_label->SetToolTip(root_tip);

        m_steps_sizer->Clear(true);
        const bool can_rebuild = recipe.has_base_snapshot() && !rebuilding;
        if (recipe.steps.empty()) {
            auto *empty_txt = new wxStaticText(m_steps_scroll, wxID_ANY, _L("No edit steps yet"));
            empty_txt->SetFont(wxGetApp().small_font());
            empty_txt->SetForegroundColour(wxColour(136, 142, 152));
            m_steps_sizer->Add(empty_txt, 0, wxALL, 4);
            m_clear_btn->Hide();
        } else {
            for (size_t i = 0; i < recipe.steps.size(); ++i) {
                const MeshEditRecipe::Step &step = recipe.steps[i];
                const uint32_t step_id = step.step_id;

                auto *row = new wxPanel(m_steps_scroll, wxID_ANY);
                wxGetApp().UpdateDarkUI(row);
                auto *row_sizer = new wxBoxSizer(wxHORIZONTAL);

                auto *cb = new wxCheckBox(row, wxID_ANY, "");
                cb->SetValue(!step.suppressed);
                cb->Enable(can_rebuild);
                if (!recipe.has_base_snapshot())
                    cb->SetToolTip(_L("Base mesh snapshot is missing; reload the source file to enable toggle."));
                else
                    cb->SetToolTip(step.suppressed ? _L("Unsuppress step") : _L("Suppress step"));
                const wxString lbl_str = wxString::Format("%d. %s", int(i + 1), step_label(step));
                auto *lbl = new wxStaticText(row, wxID_ANY, lbl_str, wxDefaultPosition, wxDefaultSize, wxST_ELLIPSIZE_END);
                lbl->SetFont(wxGetApp().small_font());
                lbl->SetMinSize(wxSize(1, -1));
                if (step.suppressed || step.last_status == MeshEditRecipe::TargetStatus::BlockedByDependency)
                    lbl->SetForegroundColour(wxColour(136, 142, 152));

                const MeshEditRecipe::TargetStatus disp_st = step.suppressed
                    ? MeshEditRecipe::TargetStatus::Suppressed
                    : step.last_status;
                const wxString st_text = "[" + _L(MeshEditRecipe::target_status_label(disp_st)) + "]";
                auto *st_lbl = new wxStaticText(row, wxID_ANY, st_text);
                st_lbl->SetFont(wxGetApp().small_font());
                st_lbl->SetForegroundColour(status_color(disp_st));

                cb->Bind(wxEVT_CHECKBOX, [this, obj_idx, vol_idx, inst_idx, step_id, row, lbl, st_lbl](wxCommandEvent &evt) {
                    if (!m_plater || m_worker.valid())
                        return;
                    const auto &objs = m_plater->model().objects;
                    if (obj_idx < 0 || obj_idx >= int(objs.size()) || vol_idx < 0 || vol_idx >= int(objs[obj_idx]->volumes.size()))
                        return;
                    const ModelVolume *vol = objs[obj_idx]->volumes[vol_idx];
                    if (!vol->edit_recipe.has_base_snapshot())
                        return;
                    const bool checked = evt.IsChecked();
                    lbl->SetForegroundColour(checked ? wxGetApp().get_label_clr_default() : wxColour(136, 142, 152));
                    st_lbl->SetLabel("[" + _L("Pending...") + "]");
                    st_lbl->SetForegroundColour(wxColour(230, 158, 36));
                    row->Layout();
                    auto steps = vol->edit_recipe.steps;
                    for (auto &s : steps) {
                        if (s.step_id == step_id) {
                            s.suppressed = !checked;
                            break;
                        }
                    }
                    start_rebuild(obj_idx, vol_idx, inst_idx, step_id, std::move(steps),
                        checked ? _L("Unsuppress feature step") : _L("Suppress feature step"));
                });

                wxString tip = lbl_str + "\n" + _L(MeshEditRecipe::target_status_label(disp_st));
                if (!step.last_reason.empty())
                    tip += "\n" + from_u8(step.last_reason);
                if (can_rebuild && !step.suppressed) {
                    tip += "\n" + _L("Double-click to edit parameters");
                    lbl->Bind(wxEVT_LEFT_DCLICK, [this, obj_idx, vol_idx, inst_idx, vol_uid, step_id](wxMouseEvent &) {
                        edit_step(obj_idx, vol_idx, inst_idx, vol_uid, step_id);
                    });
                }
                lbl->SetToolTip(tip);
                st_lbl->SetToolTip(tip);
                row->SetToolTip(tip);

                row_sizer->Add(cb, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 2);
                row_sizer->Add(lbl, 1, wxALIGN_CENTER_VERTICAL | wxRIGHT, 4);
                row_sizer->Add(st_lbl, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 3);

                if (step.kind == MeshEditRecipe::StepKind::BedBottomFinish && !step.suppressed &&
                    step.last_status == MeshEditRecipe::TargetStatus::SkippedAmbiguous) {
                    auto *rebed = new wxButton(row, wxID_ANY, _L("Re-apply to bed"), wxDefaultPosition, wxDefaultSize, wxBU_EXACTFIT);
                    rebed->SetFont(wxGetApp().small_font());
                    rebed->Enable(can_rebuild);
                    rebed->Bind(wxEVT_BUTTON, [this, obj_idx, vol_idx, inst_idx, step_id](wxCommandEvent &) {
                        wxGetApp().CallAfter([this, obj_idx, vol_idx, inst_idx, step_id]() {
                            if (!m_plater || m_worker.valid())
                                return;
                            const auto &objs = m_plater->model().objects;
                            if (obj_idx < 0 || obj_idx >= int(objs.size()) || vol_idx >= int(objs[obj_idx]->volumes.size()))
                                return;
                            const ModelObject *o = objs[obj_idx];
                            const ModelVolume *v = o->volumes[vol_idx];
                            const Transform3d wp = (inst_idx >= 0 && inst_idx < int(o->instances.size()))
                                ? (o->instances[inst_idx]->get_matrix() * v->get_matrix())
                                : v->get_matrix();
                            const Vec3d new_local_bed = (wp.linear().transpose() * (-Vec3d::UnitZ())).normalized();
                            auto steps = v->edit_recipe.steps;
                            for (auto &s : steps) {
                                if (s.step_id == step_id) {
                                    s.local_bed_normal = new_local_bed;
                                    break;
                                }
                            }
                            start_rebuild(obj_idx, vol_idx, inst_idx, step_id, std::move(steps), _L("Re-apply bed finish to current face"));
                        });
                    });
                    row_sizer->Add(rebed, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 3);
                }

                // The user picks new geometry with the original tool and appends
                // a successful replacement. Move it into the failed slot atomically.
                const auto &replacement = recipe.steps.back();
                if (can_rebuild && !step.suppressed && i + 1 < recipe.steps.size() &&
                    disp_st != MeshEditRecipe::TargetStatus::Applied &&
                    disp_st != MeshEditRecipe::TargetStatus::AlreadySatisfied &&
                    replacement.kind == step.kind && !replacement.suppressed &&
                    replacement.last_status == MeshEditRecipe::TargetStatus::Applied &&
                    replacement.face_operation == step.face_operation && replacement.edge_operation == step.edge_operation) {
                    auto *repair = new wxButton(row, wxID_ANY, _L("Repair"), wxDefaultPosition, wxDefaultSize, wxBU_EXACTFIT);
                    repair->Bind(wxEVT_BUTTON, [this, obj_idx, inst_idx, vol_idx, vol_uid, i, step_id](wxCommandEvent &) {
                        if (!m_plater || m_worker.valid()) return;
                        const auto &objs = m_plater->model().objects;
                        if (obj_idx >= int(objs.size()) || vol_idx >= int(objs[obj_idx]->volumes.size())) return;
                        const auto *volume = objs[obj_idx]->volumes[vol_idx];
                        if (volume->id().id != vol_uid) return;
                        auto steps = volume->edit_recipe.steps;
                        if (i + 1 >= steps.size() || steps[i].step_id != step_id) return;
                        const wxString prompt = step_label(steps[i]) + L" \u2190 " + step_label(steps.back()) + "\n" +
                            _L("Move the last step here to replace this failed step, including its targets and parameters?");
                        if (MessageDialog(m_parent_panel, prompt, _L("Repair"), wxYES_NO | wxNO_DEFAULT | wxICON_QUESTION).ShowModal() != wxID_YES)
                            return;
                        steps[i] = std::move(steps.back());
                        steps[i].step_id = step_id;
                        steps.pop_back();
                        start_rebuild(obj_idx, vol_idx, inst_idx, step_id, std::move(steps), _L("Repair"), true);
                    });
                    row_sizer->Add(repair, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 3);
                }

                auto *del_btn = new wxButton(row, wxID_ANY, L"\u00D7", wxDefaultPosition, wxSize(m_steps_scroll->FromDIP(24), -1), wxBU_EXACTFIT);
                del_btn->SetFont(wxGetApp().small_font());
                del_btn->Enable(can_rebuild);
                del_btn->SetToolTip(recipe.has_base_snapshot()
                    ? _L("Delete step")
                    : _L("Base mesh snapshot is missing; reload the source file to delete individual steps."));
                del_btn->Bind(wxEVT_BUTTON, [this, obj_idx, vol_idx, inst_idx, step_id, row, st_lbl](wxCommandEvent &) {
                    if (!m_plater || m_worker.valid())
                        return;
                    const auto &objs = m_plater->model().objects;
                    if (obj_idx < 0 || obj_idx >= int(objs.size()) || vol_idx < 0 || vol_idx >= int(objs[obj_idx]->volumes.size()))
                        return;
                    const ModelVolume *vol = objs[obj_idx]->volumes[vol_idx];
                    if (!vol->edit_recipe.has_base_snapshot())
                        return;
                    st_lbl->SetLabel("[" + _L("Pending...") + "]");
                    st_lbl->SetForegroundColour(wxColour(230, 158, 36));
                    row->Layout();
                    auto steps = vol->edit_recipe.steps;
                    steps.erase(std::remove_if(steps.begin(), steps.end(),
                        [step_id](const MeshEditRecipe::Step &s) { return s.step_id == step_id; }), steps.end());
                    start_rebuild(obj_idx, vol_idx, inst_idx, step_id, std::move(steps), _L("Delete feature step"));
                });
                row_sizer->Add(del_btn, 0, wxALIGN_CENTER_VERTICAL);

                row->SetSizer(row_sizer);
                auto bind_hover = [this, obj_idx, inst_idx, vol_uid, step_id](wxWindow *w) {
                    w->Bind(wxEVT_ENTER_WINDOW, [this, obj_idx, inst_idx, vol_uid, step_id](wxMouseEvent &e) {
                        set_highlight(obj_idx, inst_idx, vol_uid, step_id);
                        e.Skip();
                    });
                };
                bind_hover(row);
                bind_hover(cb);
                bind_hover(lbl);
                bind_hover(st_lbl);
                bind_hover(del_btn);

                m_steps_sizer->Add(row, 0, wxEXPAND | wxBOTTOM, 2);
            }
            m_clear_btn->Enable(!rebuilding);
            m_clear_btn->Show(true);
        }

        m_steps_scroll->FitInside();
        const int desired_h = std::clamp(m_steps_sizer->GetMinSize().GetHeight() + 6, 26, 170);
        m_steps_scroll->SetMinSize(wxSize(-1, desired_h));
        this->Show(true);
        m_clear_btn->Show(!recipe.steps.empty());
        m_rebuild_bar->Show(rebuilding);
        m_parent_panel->Layout();
        m_parent_panel->Refresh();
    }
};


// Sidebar / private

void Sidebar::show_preset_comboboxes()
{
    const bool showSLA = wxGetApp().preset_bundle->printers.get_edited_preset().printer_technology() == ptSLA;

    for (size_t i = 0; i < 4; ++i)
        m_presets_sizer->Show(i, !showSLA);

    if (m_btn_full_spectrum) {
        const bool show_btn = !showSLA && int(m_combos_filament.size()) >= 2;
        m_presets_sizer->Show(size_t(4), show_btn);
    }

    for (size_t i = 5; i < 9; ++i)
        m_presets_sizer->Show(i, showSLA);

    m_frequently_changed_parameters->Show(!showSLA);

    const Tab* tab = wxGetApp().get_tab(Preset::TYPE_PRINTER);
    bool is_prusa_slx = showSLA && tab->is_prusa_printer() && tab->printer_model() == "SLX";
    for (size_t i = 12; i < 14; ++i)
        m_presets_sizer->Show(i, is_prusa_slx);

    m_scrolled_panel->GetParent()->Layout();
    m_scrolled_panel->Refresh();
}

#ifdef _WIN32
using wxRichToolTipPopup = wxCustomBackgroundWindow<wxPopupTransientWindow>;
static wxRichToolTipPopup* get_rtt_popup(wxButton* btn)
{
    auto children = btn->GetChildren();
    for (auto child : children)
        if (child->IsShown())
            return dynamic_cast<wxRichToolTipPopup*>(child);
    return nullptr;
}

// Help function to find and check if some combobox is dropped down and then dismiss it
static bool found_and_dismiss_shown_dropdown(wxWindow* win)
{
    auto children = win->GetChildren();
    if (children.IsEmpty()) {
        if (auto dd = dynamic_cast<DropDown*>(win); dd && dd->IsShown()) {
            dd->CallDismissAndNotify();
            return true;
        }
    }

    for (auto child : children) {
        if (found_and_dismiss_shown_dropdown(child))
            return true;
    }
    return false;
}

static void show_rich_tip(const wxString& tooltip, wxButton* btn)
{   
    if (tooltip.IsEmpty())
        return;

    // Currently state (propably wxWidgets issue) : 
    // When second wxPopupTransientWindow is popped up, then first wxPopupTransientWindow doesn't receive EVT_DISMISS and stay on the top. 
    // New comboboxes use wxPopupTransientWindow as DropDown now
    // That is why DropDown stay on top, when we show rich tooltip for btn.
    // (see https://github.com/prusa3d/PrusaSlicer/issues/11988)

    // So, check the combo boxes and close them if necessary before showing the rich tip.
    found_and_dismiss_shown_dropdown(btn->GetParent());

    wxRichToolTip tip(tooltip, "");
    tip.SetIcon(wxICON_NONE);
    tip.SetTipKind(wxTipKind_BottomRight);
    tip.SetTitleFont(wxGetApp().normal_font());
    tip.SetBackgroundColour(wxGetApp().get_window_default_clr());

    tip.ShowFor(btn);
    // Every call of the ShowFor() creates new RichToolTip and show it.
    // Every one else are hidden. 
    // So, set a text color just for the shown rich tooltip
    if (wxRichToolTipPopup* popup = get_rtt_popup(btn)) {
        auto children = popup->GetChildren();
        for (auto child : children) {
            child->SetForegroundColour(wxGetApp().get_label_clr_default());
            // we neen just first text line for out rich tooltip
            return;
        }
    }
}

static void hide_rich_tip(wxButton* btn)
{
    if (wxRichToolTipPopup* popup = get_rtt_popup(btn))
        popup->Dismiss();
}
#endif

// Sidebar / public

Sidebar::Sidebar(Plater *parent)
    : wxPanel(parent, wxID_ANY, wxDefaultPosition, wxSize(42 * wxGetApp().em_unit(), -1)), m_plater(parent)
{
    m_scrolled_panel = new wxScrolledWindow(this);
    m_scrolled_panel->SetScrollRate(0, 5);

    SetFont(wxGetApp().normal_font());
#ifndef __APPLE__
#ifdef _WIN32
    wxGetApp().UpdateDarkUI(this);
    wxGetApp().UpdateDarkUI(m_scrolled_panel);
#else
    SetBackgroundColour(wxSystemSettings::GetColour(wxSYS_COLOUR_WINDOW));
#endif
#endif

    // Sizer in the scrolled area
    auto *scrolled_sizer = new wxBoxSizer(wxVERTICAL);
    m_scrolled_panel->SetSizer(scrolled_sizer);

    // The preset chooser
    m_presets_sizer = new wxFlexGridSizer(12, 1, 1, 2);
    m_presets_sizer->AddGrowableCol(0, 1);
    m_presets_sizer->SetFlexibleDirection(wxBOTH);

    bool is_msw = false;
#ifdef __WINDOWS__
    m_scrolled_panel->SetDoubleBuffered(true);

    m_presets_panel = new wxPanel(m_scrolled_panel, wxID_ANY, wxDefaultPosition, wxDefaultSize, wxTAB_TRAVERSAL);
    wxGetApp().UpdateDarkUI(m_presets_panel);
    m_presets_panel->SetSizer(m_presets_sizer);

    is_msw = true;
#else
    m_presets_panel = m_scrolled_panel;
#endif //__WINDOWS__

    m_filaments_sizer = new wxBoxSizer(wxVERTICAL);

    const int margin_5 = int(0.5 * wxGetApp().em_unit());// 5;

    auto init_combo = [this, margin_5](PlaterPresetComboBox **combo, wxString label, Preset::Type preset_type, bool filament) {
        auto *text = new wxStaticText(m_presets_panel, wxID_ANY, label + ":");
        text->SetFont(wxGetApp().small_font());
        *combo = new PlaterPresetComboBox(m_presets_panel, preset_type);

        auto combo_and_btn_sizer = new wxBoxSizer(wxHORIZONTAL);
        combo_and_btn_sizer->Add(*combo, 1, wxEXPAND);
        if ((*combo)->edit_btn)
            combo_and_btn_sizer->Add((*combo)->edit_btn, 0, wxALIGN_CENTER_VERTICAL|wxLEFT|wxRIGHT,
                                    int(0.3*wxGetApp().em_unit()));

        auto *sizer_presets = this->m_presets_sizer;
        auto *sizer_filaments = this->m_filaments_sizer;
        // Hide controls, which will be shown/hidden in respect to the printer technology
        text->Show(preset_type == Preset::TYPE_PRINTER);
        sizer_presets->Add(text, 0, wxALIGN_LEFT | wxEXPAND | wxRIGHT, 4);
        if (! filament) {
            combo_and_btn_sizer->ShowItems(preset_type == Preset::TYPE_PRINTER);
            sizer_presets->Add(combo_and_btn_sizer, 0, wxEXPAND | 
#ifdef __WXGTK3__
                wxRIGHT, margin_5);
#else
                wxBOTTOM, 1);
                (void)margin_5; // supress unused capture warning
#endif // __WXGTK3__
            if ((*combo)->connect_info_sizer) {
                auto tmp_h_sizer = new wxBoxSizer(wxHORIZONTAL);
                tmp_h_sizer->Add((*combo)->connect_info_sizer, 1, wxEXPAND);
                sizer_presets->Add(tmp_h_sizer, 0, wxBOTTOM, int(0.3 * wxGetApp().em_unit()));
            }
        } else {
            sizer_filaments->Add(combo_and_btn_sizer, 0, wxEXPAND |
#ifdef __WXGTK3__
                wxRIGHT, margin_5);
#else
                wxBOTTOM, 1);
#endif // __WXGTK3__
            (*combo)->set_extruder_idx(0);
            sizer_filaments->ShowItems(false);
            sizer_presets->Add(sizer_filaments, 1, wxEXPAND);
        }
    };

    m_combos_filament.push_back(nullptr);
    init_combo(&m_combo_print,         _L("Print settings"),     Preset::TYPE_PRINT,         false);
    init_combo(&m_combos_filament[0],  _L("Filament"),           Preset::TYPE_FILAMENT,      true);

    m_btn_full_spectrum = new wxButton(m_presets_panel, wxID_ANY,
                                       _L("Virtual Extruders - Color Mixing"),
                                       wxDefaultPosition, wxDefaultSize,
                                       wxBU_EXACTFIT);
    m_btn_full_spectrum->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) {
        if (GLCanvas3D *canvas = m_plater->canvas3D(); canvas != nullptr)
            canvas->reset_all_gizmos();
        FullSpectrumDialog dialog(static_cast<wxWindow*>(wxGetApp().mainframe), m_plater->model(),
                                  wxGetApp().preset_bundle->full_config());
        if (dialog.ShowModal() != wxID_OK) {
            return;
        }

        m_plater->take_snapshot(_L("Update virtual extruders"));
        Model &model = m_plater->model();
        for (unsigned int removed_id : dialog.removed_ids()) {
            for (ModelObject *object : model.objects) {
                if (object == nullptr) continue;
                if (object->config.has("extruder") && object->config.extruder() == int(removed_id))
                    object->config.erase("extruder");
                for (ModelVolume *volume : object->volumes) {
                    if (volume == nullptr) continue;
                    if (volume->config.has("extruder") && volume->config.extruder() == int(removed_id))
                        volume->config.erase("extruder");
                    if (volume->is_mm_painted()) {
                        const auto& used = volume->mm_segmentation_facets.get_data().used_states;
                        if (removed_id < used.size() && used[removed_id]) {
                            TriangleSelector selector(volume->mesh());
                            selector.deserialize(volume->mm_segmentation_facets.get_data(), false);
                            selector.remap_states({{TriangleStateType(removed_id), TriangleStateType::NONE}});
                            volume->mm_segmentation_facets.set(selector);
                        }
                    }
                }
            }
        }
        model.virtual_extruders = FullSpectrum::normalize_virtual_extruders(
            dialog.result_virtual_extruders());

        renumber_virtual_extruders(*m_plater, static_cast<unsigned int>(m_combos_filament.size()));

        for (size_t obj_idx = 0; obj_idx < model.objects.size(); ++obj_idx)
            m_object_list->update_info_items(obj_idx);

        m_plater->schedule_background_process();
        update_objects_list_extruder_column(m_combos_filament.size());
        m_object_list->Refresh();
        if (GLCanvas3D *canvas = m_plater->canvas3D(); canvas != nullptr) {
            canvas->reload_scene(true);
        }
    });
    m_btn_full_spectrum->Show(false);
#ifdef _WIN32
    wxGetApp().UpdateDarkUI(m_btn_full_spectrum, true);
#endif
    {
        auto *btn_row_sizer = new wxBoxSizer(wxHORIZONTAL);
        btn_row_sizer->Add(m_btn_full_spectrum, 1, wxEXPAND);
        const int gear_col_width = m_combos_filament[0]->edit_btn->GetBestSize().GetWidth()
                                 + 2 * int(0.3 * wxGetApp().em_unit());
        btn_row_sizer->AddSpacer(gear_col_width);
        m_presets_sizer->Add(btn_row_sizer, 0, wxEXPAND | wxBOTTOM, 2);
    }

    init_combo(&m_combo_sla_print,     _L("SLA print settings"), Preset::TYPE_SLA_PRINT,     false);
    init_combo(&m_combo_sla_material,  _L("SLA material"),       Preset::TYPE_SLA_MATERIAL,  false);
    init_combo(&m_combo_printer,       _L("Printer"),            Preset::TYPE_PRINTER,       false);

    init_workflow_combo(margin_5);

    wxBoxSizer* params_sizer = new wxBoxSizer(wxVERTICAL);

    // Frequently changed parameters
    m_frequently_changed_parameters = std::make_unique<FreqChangedParams>(m_scrolled_panel);
    params_sizer->Add(m_frequently_changed_parameters->get_sizer(), 0, wxEXPAND | wxTOP | wxBOTTOM
#ifdef __WXGTK3__
        | wxRIGHT
#endif // __WXGTK3__
        , wxOSX ? 1 : margin_5);
    if (m_btn_full_spectrum)
        m_presets_sizer->Show(size_t(4), int(m_combos_filament.size()) >= 2);

    // Object List
    m_object_list = new ObjectList(m_scrolled_panel);
    params_sizer->Add(m_object_list->get_sizer(), 1, wxEXPAND);

    // Feature Tree (docked directly below Object List)
    m_feature_tree = new FeatureTreePanel(m_scrolled_panel, m_plater);
    params_sizer->Add(m_feature_tree, 0, wxEXPAND | wxTOP, margin_5);

    // Object Manipulations
    m_object_manipulation = std::make_unique<ObjectManipulation>(m_scrolled_panel);
    m_object_manipulation->Hide();
    params_sizer->Add(m_object_manipulation->get_sizer(), 0, wxEXPAND | wxTOP, margin_5);

    // Frequently Object Settings
    m_object_settings = std::make_unique<ObjectSettings>(m_scrolled_panel);
    m_object_settings->Hide();
    params_sizer->Add(m_object_settings->get_sizer(), 0, wxEXPAND | wxTOP, margin_5);

    // Object Layers
    m_object_layers = std::make_unique<ObjectLayers>(m_scrolled_panel);
    m_object_layers->Hide();
    params_sizer->Add(m_object_layers->get_sizer(), 0, wxEXPAND | wxTOP, margin_5);

    // Info boxes
    m_object_info = new ObjectInfo(m_scrolled_panel);
    m_sliced_info = new SlicedInfo(m_scrolled_panel);

    int size_margin = wxGTK3 ? wxLEFT | wxRIGHT : wxLEFT;

    is_msw ?
        scrolled_sizer->Add(m_presets_panel, 0, wxEXPAND | size_margin, margin_5) :
        scrolled_sizer->Add(m_presets_sizer, 0, wxEXPAND | size_margin, margin_5);
    scrolled_sizer->Add(params_sizer, 1, wxEXPAND | size_margin, margin_5);
    scrolled_sizer->Add(m_object_info, 0, wxEXPAND | wxTOP | size_margin, margin_5);
    scrolled_sizer->Add(m_sliced_info, 0, wxEXPAND | wxTOP | size_margin, margin_5);

    // Buttons underneath the scrolled area

    // rescalable bitmap buttons "Send to printer" and "Remove device" 

    auto init_scalable_btn = [this](ScalableButton** btn, const std::string& icon_name, wxString tooltip = wxEmptyString)
    {
#ifdef __APPLE__
        int bmp_px_cnt = 16;
#else
        int bmp_px_cnt = 32;
#endif //__APPLE__
        ScalableBitmap bmp = ScalableBitmap(this, icon_name, bmp_px_cnt);
        *btn = new ScalableButton(this, wxID_ANY, bmp, "", wxBU_EXACTFIT);
        wxGetApp().SetWindowVariantForButton((*btn));

#ifdef _WIN32
        (*btn)->Bind(wxEVT_ENTER_WINDOW, [tooltip, btn, this](wxMouseEvent& event) {
            show_rich_tip(tooltip, *btn);
            event.Skip();
        });
        (*btn)->Bind(wxEVT_LEAVE_WINDOW, [btn, this](wxMouseEvent& event) {
            hide_rich_tip(*btn);
            event.Skip();
        });
#else
        (*btn)->SetToolTip(tooltip);
#endif // _WIN32
        (*btn)->Hide();
    };

    init_scalable_btn(&m_btn_send_gcode   , "export_gcode", _L("Send to printer") + " " +GUI::shortkey_ctrl_prefix() + "Shift+G");
	init_scalable_btn(&m_btn_export_gcode_removable, "export_to_sd", _L("Export to SD card / Flash drive") + " " + GUI::shortkey_ctrl_prefix() + "U");

    // regular buttons "Slice now" and "Export G-code" 

#ifdef _WIN32
    const int scaled_height = m_btn_export_gcode_removable->GetBitmapHeight();
#else
    const int scaled_height = m_btn_export_gcode_removable->GetBitmapHeight() + 4;
#endif
    auto init_btn = [this](wxButton **btn, wxString label, const int button_height) {
        *btn = new wxButton(this, wxID_ANY, label, wxDefaultPosition,
                            wxSize(-1, button_height), wxBU_EXACTFIT);
        wxGetApp().SetWindowVariantForButton((*btn));
        (*btn)->SetFont(wxGetApp().bold_font());
        wxGetApp().UpdateDarkUI((*btn), true);
    };

    init_btn(&m_btn_export_gcode, _L("Export G-code") + dots , scaled_height);
    init_btn(&m_btn_reslice     , _L("Slice now")            , scaled_height);
    init_btn(&m_btn_connect_gcode, _L("Send to Connect"), scaled_height);

    enable_buttons(false);

    m_btns_sizer = new wxBoxSizer(wxVERTICAL);

    auto *complect_btns_sizer = new wxBoxSizer(wxHORIZONTAL);
    complect_btns_sizer->Add(m_btn_export_gcode, 1, wxEXPAND);
    complect_btns_sizer->Add(m_btn_connect_gcode, 1, wxEXPAND | wxLEFT, margin_5);
    complect_btns_sizer->Add(m_btn_send_gcode, 0, wxLEFT, margin_5);
	complect_btns_sizer->Add(m_btn_export_gcode_removable, 0, wxLEFT, margin_5);

    m_btns_sizer->Add(m_btn_reslice, 0, wxEXPAND | wxTOP, margin_5);
    m_btns_sizer->Add(complect_btns_sizer, 0, wxEXPAND | wxTOP, margin_5);

    auto *sizer = new wxBoxSizer(wxVERTICAL);
    sizer->Add(m_scrolled_panel, 1, wxEXPAND);

    const int buttons_sizer_flags{
        wxEXPAND
        | wxLEFT
        | wxBOTTOM
#ifndef _WIN32
        | wxRIGHT
#endif // __linux__
    };
    sizer->Add(m_btns_sizer, 0, buttons_sizer_flags, margin_5);

    m_autoslicing_btns_sizer = new wxBoxSizer(wxHORIZONTAL);

	init_scalable_btn(&m_btn_export_all_gcode_removable, "export_to_sd", _L("Export all to SD card / Flash drive") + " " + GUI::shortkey_ctrl_prefix() + "U");
    init_btn(&m_btn_export_all_gcode, _L("Export all G-codes") + dots, scaled_height);
    init_btn(&m_btn_connect_gcode_all, _L("Send all to Connect"), scaled_height);

    m_autoslicing_btns_sizer->Add(m_btn_export_all_gcode, 1, wxEXPAND);
    m_autoslicing_btns_sizer->Add(m_btn_connect_gcode_all, 1, wxEXPAND | wxLEFT, margin_5);
	m_autoslicing_btns_sizer->Add(m_btn_export_all_gcode_removable, 0, wxLEFT, margin_5);

    m_autoslicing_btns_sizer->Show(false);

    sizer->Add(m_autoslicing_btns_sizer, 0, buttons_sizer_flags | wxTOP, margin_5);
    SetSizer(sizer);

    // Events
    m_btn_export_gcode->Bind(wxEVT_BUTTON, [this](wxCommandEvent&) { m_plater->export_gcode(false); });
    m_btn_reslice->Bind(wxEVT_BUTTON, [this](wxCommandEvent&)
    {
        if (m_plater->canvas3D()->get_gizmos_manager().is_in_editing_mode(true))
            return;

        const bool export_gcode_after_slicing = wxGetKeyState(WXK_SHIFT);
        if (export_gcode_after_slicing)
            m_plater->export_gcode(true);
        else
            m_plater->reslice();
        m_plater->select_view_3D("Preview");
    });

#ifdef _WIN32
    m_btn_reslice->Bind(wxEVT_ENTER_WINDOW, [this](wxMouseEvent& event) {
        show_rich_tip(m_reslice_btn_tooltip, m_btn_reslice);
        event.Skip();
    });
    m_btn_reslice->Bind(wxEVT_LEAVE_WINDOW, [this](wxMouseEvent& event) {
        hide_rich_tip(m_btn_reslice);
        event.Skip();
    });
#endif // _WIN32

    m_btn_send_gcode->Bind(wxEVT_BUTTON, [this](wxCommandEvent&) { m_plater->send_gcode(); });
    m_btn_export_gcode_removable->Bind(wxEVT_BUTTON, [this](wxCommandEvent&) { m_plater->export_gcode(true); });
    m_btn_connect_gcode->Bind(wxEVT_BUTTON, [this](wxCommandEvent&) { m_plater->connect_gcode(); });

    this->Bind(wxEVT_COMBOBOX, &Sidebar::on_select_preset, this);

    m_btn_export_all_gcode->Bind(wxEVT_BUTTON, [this](wxCommandEvent&) {
        this->m_plater->export_all_gcodes(false);
    });

    m_btn_export_all_gcode_removable->Bind(wxEVT_BUTTON, [this](wxCommandEvent&) {
        this->m_plater->export_all_gcodes(true);
    });

    m_btn_connect_gcode_all->Bind(wxEVT_BUTTON, [this](wxCommandEvent&) {
        this->m_plater->connect_gcode_all();
    });
}

Sidebar::~Sidebar()
{
    if (m_feature_tree)
        m_feature_tree->shutdown();
}

void Sidebar::init_filament_combo(PlaterPresetComboBox** combo, int extr_idx)
{
    *combo = new PlaterPresetComboBox(m_presets_panel, Slic3r::Preset::TYPE_FILAMENT);
    (*combo)->set_extruder_idx(extr_idx);

    auto combo_and_btn_sizer = new wxBoxSizer(wxHORIZONTAL);
    combo_and_btn_sizer->Add(*combo, 1, wxEXPAND);
    combo_and_btn_sizer->Add((*combo)->edit_btn, 0, wxALIGN_CENTER_VERTICAL | wxLEFT | wxRIGHT,
                            int(0.3*wxGetApp().em_unit()));

    this->m_filaments_sizer->Add(combo_and_btn_sizer, 1, wxEXPAND |
#ifdef __WXGTK3__
        wxRIGHT, int(0.5 * wxGetApp().em_unit()));
#else
        wxBOTTOM, 1);
#endif // __WXGTK3__
}

void Sidebar::remove_unused_filament_combos(const size_t current_extruder_count)
{
    if (current_extruder_count >= m_combos_filament.size())
        return;
    auto sizer_filaments = this->m_filaments_sizer;
    while (m_combos_filament.size() > current_extruder_count) {
        const int last = m_combos_filament.size() - 1;
        sizer_filaments->Remove(last);
        (*m_combos_filament[last]).Destroy();
        m_combos_filament.pop_back();
    }
}

void Sidebar::update_all_filament_comboboxes()
{
    for (PlaterPresetComboBox* cb : m_combos_filament)
        cb->update();
}

void Sidebar::update_workflow_combobox_if_needed()
{
    PresetBundle &preset_bundle = *wxGetApp().preset_bundle;
    const Tab *tab = wxGetApp().get_tab(Preset::TYPE_PRINTER);
    if (tab->is_prusa_printer() && tab->printer_model() == "SLX") {
        // lmTODO -> set correct items and selection

        std::string material_uuid;
        if (const DynamicPrintConfig& config = preset_bundle.sla_materials.get_edited_preset().config; config.has("material_uuid"))
            material_uuid = config.opt_string("material_uuid");

        // Get sorted list of available workflows, including "no workflow" item with empty uuid.
        m_available_workflows = m_plater->get_workflow_manager().workflows_for_material_sorted(material_uuid);

        // Now actually update the combobox.
        m_workflow->Clear();
        int default_id = 0;
        int id = 0;
        for (size_t i=0; i<m_available_workflows.size(); ++i) {
            m_workflow->Append(from_u8(m_available_workflows[i].name), *get_bmp_bundle("sla_printer"));
            if (m_available_workflows[i].is_default)
                default_id = id;
            ++id;
        }
        m_workflow->Select(default_id);

        m_plater->model().sla_workflow_uuid = m_available_workflows[default_id].uuid;
    }
}

void Sidebar::update_all_preset_comboboxes()
{
    PresetBundle &preset_bundle = *wxGetApp().preset_bundle;
    const auto print_tech = preset_bundle.printers.get_edited_preset().printer_technology();

    // Update the print choosers to only contain the compatible presets, update the dirty flags.
    if (print_tech == ptFFF)
        m_combo_print->update();
    else {
        m_combo_sla_print->update();
        m_combo_sla_material->update();

        update_workflow_combobox_if_needed();
    }
    // Update the printer choosers, update the dirty flags.
    m_combo_printer->update();
    // Update the filament choosers to only contain the compatible presets, update the color preview,
    // update the dirty flags.
    if (print_tech == ptFFF) {
        update_all_filament_comboboxes();
    }
}

void Sidebar::update_printer_presets_combobox()
{
    m_combo_printer->update();
    Layout();
}

void Sidebar::update_presets(Preset::Type preset_type)
{
    PresetBundle &preset_bundle = *wxGetApp().preset_bundle;
    const auto print_tech = preset_bundle.printers.get_edited_preset().printer_technology();

    switch (preset_type) {
    case Preset::TYPE_FILAMENT:
    {
        const size_t extruder_cnt = print_tech != ptFFF ? 1 :
                                dynamic_cast<ConfigOptionFloats*>(preset_bundle.printers.get_edited_preset().config.option("nozzle_diameter"))->values.size();
        const size_t filament_cnt = m_combos_filament.size() > extruder_cnt ? extruder_cnt : m_combos_filament.size();

        for (size_t i = 0; i < filament_cnt; i++)
            m_combos_filament[i]->update();

        break;
    }

    case Preset::TYPE_PRINT:
        m_combo_print->update();
        break;

    case Preset::TYPE_SLA_PRINT:
        m_combo_sla_print->update();
        break;

    case Preset::TYPE_SLA_MATERIAL:
        m_combo_sla_material->update();
        update_workflow_combobox_if_needed();
        break;

    case Preset::TYPE_PRINTER:
    {
        update_all_preset_comboboxes();
#if 1 // #ysFIXME_delete_after_test_of (PS 2.6.2) >> it looks like CallAfter() is no need [issue with disapearing of comboboxes are not reproducible]
        show_preset_comboboxes();
#else
        // CallAfter is really needed here to correct layout of the preset comboboxes,
        // when printer technology is changed during a project loading AND/OR switching the application mode.
        // Otherwise, some of comboboxes are invisible 
        CallAfter([this]() { show_preset_comboboxes(); });
#endif
        break;
    }

    default: break;
    }

    // Synchronize config.ini with the current selections.
    wxGetApp().preset_bundle->export_selections(*wxGetApp().app_config);
}

void Sidebar::on_select_preset(wxCommandEvent& evt)
{
    /** Note: The sidebar handles all wxEVT_COMBOBOX events emitted by its owned comboboxes.
     * With the introduction of additional combobox types beyond PlaterPresetComboBox,
     * we must now explicitly verify that the event originated from other combobox before processing.
     **/
    if (evt.GetEventObject() == m_workflow) {
        on_workflow_changed();
        return;
    }

    PlaterPresetComboBox* combo = static_cast<PlaterPresetComboBox*>(evt.GetEventObject());
    Preset::Type preset_type = combo->get_type();

    // see https://github.com/prusa3d/PrusaSlicer/issues/3889
    // Under OSX: in case of use of a same names written in different case (like "ENDER" and "Ender"),
    // m_presets_choice->GetSelection() will return first item, because search in PopupListCtrl is case-insensitive.
    // So, use GetSelection() from event parameter 
    int selection = evt.GetSelection();

    auto idx = combo->get_extruder_idx();

    //! Because of The MSW and GTK version of wxBitmapComboBox derived from wxComboBox,
    //! but the OSX version derived from wxOwnerDrawnCombo.
    //! So, to get selected string we do
    //!     combo->GetString(combo->GetSelection())
    //! instead of
    //!     combo->GetStringSelection().ToUTF8().data());

    std::string preset_name = wxGetApp().preset_bundle->get_preset_name_by_alias(preset_type,
                              Preset::remove_suffix_modified(into_u8(combo->GetString(selection))), idx);

    std::string last_selected_ph_printer_name = combo->get_selected_ph_printer_name();

    bool select_preset = !combo->selection_is_changed_according_to_physical_printers();
    // TODO: ?
    if (preset_type == Preset::TYPE_FILAMENT) {
        wxGetApp().preset_bundle->set_filament_preset(idx, preset_name);

        TabFilament* tab = dynamic_cast<TabFilament*>(wxGetApp().get_tab(Preset::TYPE_FILAMENT));
        if (tab && combo->get_extruder_idx() == tab->get_active_extruder() && !tab->select_preset(preset_name)) {
            // revert previously selection
            const std::string& old_name = wxGetApp().preset_bundle->filaments.get_edited_preset().name;
                                          wxGetApp().preset_bundle->set_filament_preset(idx, old_name);
        }
        else
            // Synchronize config.ini with the current selections.
            wxGetApp().preset_bundle->export_selections(*wxGetApp().app_config);
        combo->update();
    }
    else if (select_preset) {
        wxWindowUpdateLocker noUpdates(m_presets_panel);
        wxGetApp().get_tab(preset_type)->select_preset(preset_name, false, last_selected_ph_printer_name);
    }

    if (preset_type != Preset::TYPE_PRINTER || select_preset) {
        // update plater with new config
        m_plater->on_config_change(wxGetApp().preset_bundle->full_config());
    }
    if (preset_type == Preset::TYPE_PRINTER) {
        /* Settings list can be changed after printer preset changing, so
         * update all settings items for all item had it.
         * Furthermore, Layers editing is implemented only for FFF printers
         * and for SLA presets they should be deleted
         */
        m_object_list->update_object_list_by_printer_technology();
        s_multiple_beds.stop_autoslice(false);
        this->switch_from_autoslicing_mode();
        wxQueueEvent(this->m_plater, new SimpleEvent(EVT_REGENERATE_BED_THUMBNAILS));
        this->m_plater->update();
        s_print_statuses.fill(PrintStatus::idle);
        this->m_plater->canvas3D()->check_volumes_outside_state(false);
    }

#ifdef __WXMSW__
    // From the Win 2004 preset combobox lose a focus after change the preset selection
    // and that is why the up/down arrow doesn't work properly
    // (see https://github.com/prusa3d/PrusaSlicer/issues/5531 ).
    // So, set the focus to the combobox explicitly
    combo->SetFocus();
#endif
}

void Sidebar::update_reslice_btn_tooltip()
{
    wxString tooltip = wxString("Slice") + " [" + GUI::shortkey_ctrl_prefix() + "R]";
    if (m_mode != comSimple)
        tooltip += wxString("\n") + _L("Hold Shift to Slice & Export G-code");
#ifdef _WIN32
    m_reslice_btn_tooltip = tooltip;
#else
    m_btn_reslice->SetToolTip(tooltip);
#endif
}

void Sidebar::init_workflow_combo(int margin_5)
{
    auto *text = new wxStaticText(m_presets_panel, wxID_ANY, _L("Workflow") + ":");
    text->SetFont(wxGetApp().small_font());
    m_presets_sizer->Add(text, 0, wxALIGN_LEFT | wxEXPAND | wxRIGHT, 4);

    m_workflow = new BitmapComboBox(
        m_presets_panel, wxID_ANY, wxEmptyString, wxDefaultPosition, wxDefaultSize, 0, nullptr,
        wxCB_READONLY
    );

    auto combo_and_btn_sizer = new wxBoxSizer(wxHORIZONTAL);
    combo_and_btn_sizer->Add(m_workflow, 1, wxEXPAND);

    /* Not a best solution, but
     * Temporary workaround for right border alignment
     */
    auto empty_btn = new ScalableButton(
        m_presets_panel, wxID_ANY, "mirroring_transparent", wxEmptyString, wxDefaultSize,
        wxDefaultPosition, wxBU_EXACTFIT | wxNO_BORDER | wxTRANSPARENT_WINDOW
    );

    combo_and_btn_sizer->Add(
        empty_btn, 0, wxALIGN_CENTER_VERTICAL | wxLEFT | wxRIGHT, int(0.3 * wxGetApp().em_unit())
    );

    m_presets_sizer->Add(
        combo_and_btn_sizer, 0,
        wxEXPAND |
#ifdef __WXGTK3__
            wxRIGHT,
        margin_5
    );
#else
            wxBOTTOM,
        1
    );
#endif
}



void Sidebar::on_workflow_changed()
{
    if (!m_workflow->IsEmpty() && !m_available_workflows.empty()) {
        assert(m_workflow->GetCount() == m_available_workflows.size());
        m_plater->model().sla_workflow_uuid = m_available_workflows[m_workflow->GetSelection()].uuid;
    }
}

void Sidebar::msw_rescale()
{
    SetMinSize(wxSize(42 * wxGetApp().em_unit(), -1));
    m_combo_print       ->msw_rescale();
    m_combo_sla_print   ->msw_rescale();
    m_combo_sla_material->msw_rescale();
    m_combo_printer     ->msw_rescale();

    for (PlaterPresetComboBox* combo : m_combos_filament)
        combo->msw_rescale();

    m_frequently_changed_parameters->msw_rescale();
    m_object_list                  ->msw_rescale();
    if (m_feature_tree)
        m_feature_tree             ->msw_rescale();
    m_object_manipulation          ->msw_rescale();
    m_object_layers                ->msw_rescale();

#ifdef _WIN32
    const int scaled_height = m_btn_export_gcode_removable->GetBitmapHeight();
#else
    const int scaled_height = m_btn_export_gcode_removable->GetBitmapHeight() + 4;
#endif
    m_btn_export_gcode->SetMinSize(wxSize(-1, scaled_height));
    m_btn_reslice     ->SetMinSize(wxSize(-1, scaled_height));

    m_scrolled_panel->Layout();
}

void Sidebar::sys_color_changed()
{
#ifdef _WIN32
    wxWindowUpdateLocker noUpdates(this);

    for (wxWindow* win : std::vector<wxWindow*>{ this, m_sliced_info->GetStaticBox(), m_object_info->GetStaticBox(), m_btn_reslice, m_btn_export_gcode })
        wxGetApp().UpdateDarkUI(win);
    for (wxWindow* win : std::vector<wxWindow*>{ m_scrolled_panel, m_presets_panel })
        wxGetApp().UpdateAllStaticTextDarkUI(win);
    for (wxWindow* btn : std::vector<wxWindow*>{ m_btn_reslice, m_btn_export_gcode, m_btn_connect_gcode })
        wxGetApp().UpdateDarkUI(btn, true);
    if (m_btn_full_spectrum) {
        wxGetApp().UpdateDarkUI(m_btn_full_spectrum, true);
    }

    m_frequently_changed_parameters->sys_color_changed();
    m_object_settings              ->sys_color_changed();
#endif

    m_combo_print       ->sys_color_changed();
    m_combo_sla_print   ->sys_color_changed();
    m_combo_sla_material->sys_color_changed();
    m_combo_printer     ->sys_color_changed();

    for (PlaterPresetComboBox* combo : m_combos_filament)
        combo->sys_color_changed();

    m_object_list        ->sys_color_changed();
    if (m_feature_tree)
        m_feature_tree   ->sys_color_changed();
    m_object_manipulation->sys_color_changed();
    m_object_layers      ->sys_color_changed();

    // btn...->msw_rescale() updates icon on button, so use it
    m_btn_send_gcode            ->sys_color_changed();
    m_btn_export_gcode_removable->sys_color_changed();

    m_scrolled_panel->Layout();
    m_scrolled_panel->Refresh();
}

ObjectManipulation* Sidebar::obj_manipul()
{
    return m_object_manipulation.get();
}

ObjectList* Sidebar::obj_list()
{
    return m_object_list;
}

ObjectSettings* Sidebar::obj_settings()
{
    return m_object_settings.get();
}

ObjectLayers* Sidebar::obj_layers()
{
    return m_object_layers.get();
}

ConfigOptionsGroup* Sidebar::og_freq_chng_params(const bool is_fff)
{
    return m_frequently_changed_parameters->get_og(is_fff);
}

wxButton* Sidebar::get_wiping_dialog_button()
{
    return m_frequently_changed_parameters->get_wiping_dialog_button();
}

void Sidebar::update_objects_list_extruder_column(size_t extruders_count)
{
    m_object_list->update_objects_list_extruder_column(extruders_count);
}

void Sidebar::update_feature_tree()
{
    if (m_feature_tree)
        m_feature_tree->refresh();
}

void Sidebar::show_info_sizer()
{
    update_feature_tree();
    Selection& selection = wxGetApp().plater()->canvas3D()->get_selection();
    ModelObjectPtrs objects = m_plater->model().objects;
    const int obj_idx = selection.get_object_idx();
    const int inst_idx = selection.get_instance_idx();

    if (
        m_mode < comExpert
        || objects.empty()
        || obj_idx < 0
        || int(objects.size()) <= obj_idx
        || inst_idx < 0
        || int(objects[obj_idx]->instances.size()) <= inst_idx
        || objects[obj_idx]->volumes.empty() // hack to avoid crash when deleting the last object on the bed
        || (selection.is_single_full_object() && objects[obj_idx]->instances.size()> 1)
        || !(selection.is_single_full_instance() || selection.is_single_volume())
    ) {
        m_object_info->Show(false);
        return;
    }

    const ModelObject* model_object = objects[obj_idx];

    bool imperial_units = wxGetApp().app_config->get_bool("use_inches");
    double koef = imperial_units ? ObjectManipulation::mm_to_in : 1.0f;

    ModelVolume* vol = nullptr;
    Transform3d t;
    if (selection.is_single_volume()) {
        std::vector<int> obj_idxs, vol_idxs;
        wxGetApp().obj_list()->get_selection_indexes(obj_idxs, vol_idxs);
        if (vol_idxs.size() != 1)
            // Case when this fuction is called between update selection in ObjectList and on Canvas
            // Like after try to delete last solid part in object, the object is selected in ObjectLIst when just a part is still selected on Canvas
            // see https://github.com/prusa3d/PrusaSlicer/issues/7408
            return;
        vol = model_object->volumes[vol_idxs[0]];
        t = model_object->instances[inst_idx]->get_matrix() * vol->get_matrix();
    }

    Vec3d size = vol ? vol->mesh().transformed_bounding_box(t).size() : model_object->instance_bounding_box(inst_idx).size();
    m_object_info->info_size->SetLabel(wxString::Format("%.2f x %.2f x %.2f", size(0)*koef, size(1)*koef, size(2)*koef));

    const TriangleMeshStats& stats = vol ? vol->mesh().stats() : ModelProcessing::get_object_mesh_stats(model_object);

    double volume_val = stats.volume;
    if (vol)
        volume_val *= std::fabs(t.matrix().block(0, 0, 3, 3).determinant());

    m_object_info->info_volume->SetLabel(wxString::Format("%.2f", volume_val * pow(koef,3)));
    m_object_info->info_facets->SetLabel(format_wxstr(_L_PLURAL("%1% (%2$d shell)", "%1% (%2$d shells)", stats.number_of_parts),
                                                       static_cast<int>(model_object->facets_count()), stats.number_of_parts));

    wxString info_manifold_label;
    auto mesh_errors = obj_list()->get_mesh_errors_info(&info_manifold_label);
    wxString tooltip = mesh_errors.tooltip;
    m_object_info->update_warning_icon(mesh_errors.warning_icon_name);
    m_object_info->info_manifold->SetLabel(info_manifold_label);
    m_object_info->info_manifold->SetToolTip(tooltip);
    m_object_info->manifold_warning_icon->SetToolTip(tooltip);

    m_object_info->show_sizer(true);
    if (vol || model_object->volumes.size() == 1)
        m_object_info->info_icon->Hide();

    if (m_plater->printer_technology() == ptSLA) {
        for (auto item: m_object_info->sla_hidden_items)
            item->Show(false);
    }
}

void Sidebar::update_sliced_info_sizer()
{
    if (m_sliced_info->IsShown(size_t(0)))
    {
        if (m_plater->printer_technology() == ptSLA)
        {
            const SLAPrintStatistics& ps = m_plater->active_sla_print().print_statistics();
            wxString new_label = _L("Used Material (ml)") + ":";
            const bool is_supports = ps.support_used_material > 0.0;
            if (is_supports)
                new_label += format_wxstr("\n    - %s\n    - %s", _L_PLURAL("object", "objects", m_plater->model().objects.size()), _L("supports and pad"));

            wxString info_text = is_supports ?
                wxString::Format("%.2f \n%.2f \n%.2f", (ps.objects_used_material + ps.support_used_material) / 1000,
                                                       ps.objects_used_material / 1000,
                                                       ps.support_used_material / 1000) :
                wxString::Format("%.2f", (ps.objects_used_material + ps.support_used_material) / 1000);
            m_sliced_info->SetTextAndShow(siMaterial_unit, info_text, new_label);

            wxString str_total_cost = "N/A";

            DynamicPrintConfig* cfg = wxGetApp().get_tab(Preset::TYPE_SLA_MATERIAL)->get_config();
            if (cfg->option("bottle_cost")->getFloat() > 0.0 &&
                cfg->option("bottle_volume")->getFloat() > 0.0)
            {
                double material_cost = cfg->option("bottle_cost")->getFloat() / 
                                       cfg->option("bottle_volume")->getFloat();
                str_total_cost = wxString::Format("%.3f", material_cost*(ps.objects_used_material + ps.support_used_material) / 1000);                
            }
            m_sliced_info->SetTextAndShow(siCost, str_total_cost, "Cost");

            wxString t_est = "N/A";
            if (! std::isnan(ps.estimated_print_time)) {
                t_est = from_u8(short_time_ui(get_time_dhms(float(ps.estimated_print_time))));
                if (ps.estimated_print_time_tolerance > 0.)
                    t_est += from_u8(" \u00B1 ") + from_u8(short_time_ui(get_time_dhms(float(ps.estimated_print_time_tolerance))));
            }

            m_sliced_info->SetTextAndShow(siEstimatedTime, t_est, _L("Estimated printing time") + ":");

            m_plater->get_notification_manager()->set_slicing_complete_print_time(_u8L("Estimated printing time") + ": " + into_u8(t_est), m_plater->is_sidebar_collapsed());

            // Hide non-SLA sliced info parameters
            m_sliced_info->SetTextAndShow(siFilament_m, "N/A");
            m_sliced_info->SetTextAndShow(siFilament_mm3, "N/A");
            m_sliced_info->SetTextAndShow(siFilament_g, "N/A");
            m_sliced_info->SetTextAndShow(siWTNumberOfToolchanges, "N/A");
        }
        else
        {
            const PrintStatistics& ps = m_plater->active_fff_print().print_statistics();
            const bool is_wipe_tower  = ps.total_wipe_tower_filament > 0;
            const bool is_flush       = ps.total_flush_filament > 0;

            bool imperial_units = wxGetApp().app_config->get_bool("use_inches");
            double koef = imperial_units ? ObjectManipulation::in_to_mm : 1000.0;

            wxString new_label =
                imperial_units ? _L("Used Filament (in)") : _L("Used Filament (m)");
            if (is_wipe_tower || is_flush) {
                new_label += format_wxstr(":\n    - %1%", _L("objects"));

                if (is_wipe_tower) {
                    new_label += format_wxstr("\n    - %1%", _L("wipe tower"));
                }

                if (is_flush) {
                    new_label += format_wxstr("\n    - %1%", _L("flush"));
                }
            }

            wxString info_text;
            if (is_wipe_tower || is_flush) {
                const double total_objects_used_filament =
                    ps.total_used_filament - ps.total_wipe_tower_filament - ps.total_flush_filament;
                info_text = wxString::Format(
                    "%.2f \n%.2f",
                    ps.total_used_filament / koef,
                    total_objects_used_filament / koef
                );

                if (is_wipe_tower) {
                    info_text += wxString::Format(" \n%.2f", ps.total_wipe_tower_filament / koef);
                }

                if (is_flush) {
                    info_text += wxString::Format(" \n%.2f", ps.total_flush_filament / koef);
                }
            } else {
                info_text = wxString::Format("%.2f", ps.total_used_filament / koef);
            }

            m_sliced_info->SetTextAndShow(siFilament_m, info_text, new_label);

            koef = imperial_units ? pow(ObjectManipulation::mm_to_in, 3) : 1.0f;
            new_label = imperial_units ? _L("Used Filament (in³)") : _L("Used Filament (mm³)");
            info_text = wxString::Format("%.2f", imperial_units ? ps.total_extruded_volume * koef : ps.total_extruded_volume);
            m_sliced_info->SetTextAndShow(siFilament_mm3,  info_text,      new_label);

            if (ps.total_weight == 0.0)
                m_sliced_info->SetTextAndShow(siFilament_g, "N/A");
            else {
                new_label = _L("Used Filament (g)");
                info_text = wxString::Format("%.2f", ps.total_weight);

                if (ps.filament_stats.size() > 1)
                    new_label += ":";

                const auto& extruders_filaments = wxGetApp().preset_bundle->extruders_filaments;
                for (const auto& [filament_id, filament_vol] : ps.filament_stats) {
                    assert(filament_id < extruders_filaments.size());
                    if (const Preset* preset = extruders_filaments[filament_id].get_selected_preset()) {
                        const double filament_density =
                            preset->config.opt_float("filament_density", 0);

                        double filament_weight;
                        if (ps.filament_stats.size() == 1) {
                            filament_weight = ps.total_weight;
                        } else {
                            filament_weight = filament_vol * filament_density/* *2.4052f*/ * 0.001; // assumes 1.75mm filament diameter;

                            new_label += "\n    - " + format_wxstr(_L("Filament at extruder %1%"), filament_id + 1);
                            info_text += wxString::Format("\n%.2f", filament_weight);
                        }

                        double spool_weight = preset->config.opt_float("filament_spool_weight", 0);
                        if (spool_weight != 0.0) {
                            new_label += "\n      " + _L("(including spool)");
                            info_text += wxString::Format(" (%.2f)\n", filament_weight + spool_weight);
                        }

                        if (is_wipe_tower || is_flush) {
                            double flush_vol = 0.;
                            if (auto it = ps.flush_stats.find(filament_id);
                                it != ps.flush_stats.end()) {
                                flush_vol = it->second;
                            }

                            double wipe_tower_vol = 0.;
                            if (auto it = ps.wipe_tower_stats.find(filament_id);
                                it != ps.wipe_tower_stats.end()) {
                                wipe_tower_vol = it->second;
                            }

                            const double objects_weight = (filament_vol - flush_vol - wipe_tower_vol) *
                                filament_density * 0.001;

                            new_label += "\n        - " + _L("objects");
                            info_text += wxString::Format("\n%.2f", objects_weight);

                            if (is_wipe_tower) {
                                new_label += "\n        - " + _L("wipe tower");
                                info_text += wxString::Format(
                                    "\n%.2f", wipe_tower_vol * filament_density * 0.001
                                );
                            }

                            if (is_flush) {
                                new_label += "\n        - " + _L("flush");
                                info_text +=
                                    wxString::Format("\n%.2f", flush_vol * filament_density * 0.001);
                            }
                        }
                    }
                }

                m_sliced_info->SetTextAndShow(siFilament_g, info_text, new_label);
            }

            new_label = _L("Cost");
            if (is_wipe_tower || is_flush) {
                new_label += format_wxstr(":\n    - %1%", _L("objects"));

                if (is_wipe_tower) {
                    new_label += format_wxstr("\n    - %1%", _L("wipe tower"));
                }

                if (is_flush) {
                    new_label += format_wxstr("\n    - %1%", _L("flush"));
                }
            }

            if (ps.total_cost == 0.) {
                info_text = "N/A";
            } else if (is_wipe_tower || is_flush) {
                const double total_objects_cost =
                    ps.total_cost - ps.total_wipe_tower_cost - ps.total_flush_cost;
                info_text = wxString::Format("%.2f \n%.2f", ps.total_cost, total_objects_cost);

                if (is_wipe_tower) {
                    info_text += wxString::Format(" \n%.2f", ps.total_wipe_tower_cost);
                }

                if (is_flush) {
                    info_text += wxString::Format(" \n%.2f", ps.total_flush_cost);
                }
            } else {
                info_text = wxString::Format("%.2f", ps.total_cost);
            }

            m_sliced_info->SetTextAndShow(siCost, info_text,      new_label);

            if (ps.estimated_normal_print_time == "N/A" && ps.estimated_silent_print_time == "N/A")
                m_sliced_info->SetTextAndShow(siEstimatedTime, "N/A");
            else {
                info_text = "";
                new_label = _L("Estimated printing time") + ":";
                if (ps.estimated_normal_print_time != "N/A") {
                    new_label += format_wxstr("\n   - %1%", _L("normal mode"));
                    info_text += format_wxstr("\n%1%", short_time_ui(ps.estimated_normal_print_time));

                    m_plater->get_notification_manager()->set_slicing_complete_print_time(_u8L("Estimated printing time") + ": " + ps.estimated_normal_print_time, m_plater->is_sidebar_collapsed());

                }
                if (ps.estimated_silent_print_time != "N/A") {
                    new_label += format_wxstr("\n   - %1%", _L("stealth mode"));
                    info_text += format_wxstr("\n%1%", short_time_ui(ps.estimated_silent_print_time));
                }
                m_sliced_info->SetTextAndShow(siEstimatedTime, info_text, new_label);
            }

            m_sliced_info->SetTextAndShow(siWTNumberOfToolchanges, ps.total_toolchanges > 0 ? wxString::Format("%.d", ps.total_toolchanges) : "N/A");

            // Hide non-FFF sliced info parameters
            m_sliced_info->SetTextAndShow(siMaterial_unit, "N/A");
        }
    }

    Layout();
}

void Sidebar::show_sliced_info_sizer(const bool show)
{
    if (m_autoslicing_mode) {
        return;
    }

    wxWindowUpdateLocker freeze_guard(this);

    m_sliced_info->Show(show);
    if (show)
        update_sliced_info_sizer();

    Layout();
    m_scrolled_panel->Refresh();
}

void Sidebar::show_btns_sizer(const bool show)
{
    if (m_autoslicing_mode) {
        return;
    }

    wxWindowUpdateLocker freeze_guard(this);
    m_btns_sizer->Show(show);

    Layout();
    m_scrolled_panel->Refresh();
}

void Sidebar::show_bulk_btns_sizer(const bool show)
{
    wxWindowUpdateLocker freeze_guard(this);
    m_autoslicing_btns_sizer->Show(show);

    Layout();
    m_scrolled_panel->Refresh();
}

void Sidebar::enable_buttons(bool enable)
{
    m_btn_reslice->Enable(enable);
    m_btn_export_gcode->Enable(enable);
    m_btn_send_gcode->Enable(enable);
    m_btn_export_gcode_removable->Enable(enable);
    m_btn_connect_gcode->Enable(enable);
}

void Sidebar::enable_bulk_buttons(bool enable)
{
    m_btn_export_all_gcode->Enable(enable);
    m_btn_export_all_gcode_removable->Enable(enable);
    m_btn_connect_gcode_all->Enable(enable);
}

bool Sidebar::show_reslice(bool show) const {
    if (this->m_autoslicing_mode) {
        return false;
    }
    return m_btn_reslice->Show(show);
}
bool Sidebar::show_export(bool show) const {
    if (this->m_autoslicing_mode) {
        return false;
    }
    return m_btn_export_gcode->Show(show);
}
bool Sidebar::show_send(bool show) const {
    if (this->m_autoslicing_mode) {
        return false;
    }
    return m_btn_send_gcode->Show(show);
}
bool Sidebar::show_export_removable(bool show) const {
    if (this->m_autoslicing_mode) {
        return false;
    }
    return m_btn_export_gcode_removable->Show(show);
}
bool Sidebar::show_connect(bool show) const {
    if (this->m_autoslicing_mode) {
        return false;
    }
    return m_btn_connect_gcode->Show(show);
}

bool Sidebar::show_export_all(bool show) const {
    return m_btn_export_all_gcode->Show(show);
};
bool Sidebar::show_export_removable_all(bool show) const {
    return m_btn_export_all_gcode_removable->Show(show);
};
bool Sidebar::show_connect_all(bool show) const {
    return m_btn_connect_gcode_all->Show(show);
};

void Sidebar::switch_to_autoslicing_mode() {
    this->show_sliced_info_sizer(false);
    this->show_btns_sizer(false);
    this->m_autoslicing_mode = true;
}

void Sidebar::switch_from_autoslicing_mode() {
    if (!this->m_autoslicing_mode) {
        return;
    }
    this->m_autoslicing_mode = false;
    this->show_sliced_info_sizer(true);
    this->show_bulk_btns_sizer(false);
}


void Sidebar::update_mode()
{
    m_mode = wxGetApp().get_mode();

    update_reslice_btn_tooltip();

    wxWindowUpdateLocker noUpdates(this);

    if (m_mode == comSimple)
        m_object_manipulation->set_coordinates_type(ECoordinatesType::World);

    m_object_list->get_sizer()->Show(m_mode > comSimple);

    m_object_list->unselect_objects();
    m_object_list->update_selections();

    Layout();
}

void Sidebar::set_btn_label(const ActionButtonType btn_type, const wxString& label) const
{
    switch (btn_type)
    {
    case ActionButtonType::Reslice:   m_btn_reslice->SetLabelText(label);        break;
    case ActionButtonType::Export:    m_btn_export_gcode->SetLabelText(label);   break;
    case ActionButtonType::SendGCode: /*m_btn_send_gcode->SetLabelText(label);*/ break;
    case ActionButtonType::Connect: /*m_btn_connect_gcode->SetLabelText(label);*/ break;
    }
}

void Sidebar::collapse(bool collapse)
{
    is_collapsed = collapse;

    this->Show(!collapse);
    m_plater->Layout();

    // save collapsing state to the AppConfig
    if (wxGetApp().is_editor())
        wxGetApp().app_config->set("collapsed_sidebar", collapse ? "1" : "0");
}

void Sidebar::update_ui_from_settings()
{
    m_object_manipulation->update_ui_from_settings();
    show_info_sizer();
    update_sliced_info_sizer();
    m_object_list->apply_volumes_order();
}

void Sidebar::set_extruders_count(size_t extruders_count)
{
    if (extruders_count == m_combos_filament.size())
        return;

    renumber_virtual_extruders(*m_plater, static_cast<unsigned int>(extruders_count), true);

    dynamic_cast<TabFilament*>(wxGetApp().get_tab(Preset::TYPE_FILAMENT))->update_extruder_combobox();

    wxWindowUpdateLocker noUpdates_scrolled_panel(this);

    size_t i = m_combos_filament.size();
    while (i < extruders_count)
    {
        PlaterPresetComboBox* filament_choice;
        init_filament_combo(&filament_choice, i);
        m_combos_filament.push_back(filament_choice);

        // initialize selection
        filament_choice->update();
        ++i;
    }

    // remove unused choices if any
    remove_unused_filament_combos(extruders_count);

    if (m_btn_full_spectrum && m_presets_sizer) {
        m_presets_sizer->Show(size_t(4), int(extruders_count) >= 2);
        m_presets_sizer->Layout();
    }

    Layout();
    m_scrolled_panel->Refresh();
}


}}    // namespace Slic3r::GUI
