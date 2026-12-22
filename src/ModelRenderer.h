////////////////////////////////////////////////////////////////////////////////
// Copyright (C) 2021 Theodore Chang, Minghao Li
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.
////////////////////////////////////////////////////////////////////////////////

#ifndef MODELRENDERER_H
#define MODELRENDERER_H

#include <PlotSetting.h>
#include <QOpenGLBuffer>
#include <QOpenGLFramebufferObject>
#include <QOpenGLShaderProgram>
#include <cstdint>
#include <memory>
#include <vector>

class Database;

class ModelRenderer final : public PlotSetting {
    Q_OBJECT
public:
    using PlotSetting::PlotSetting;

    void setModel(Database*);

signals:
    void modelChanged();
    void modelAboutToDelete();
    void nodeClicked(int);
    void elementClicked(int);
    void selectionCleared();

public slots:
    void resetView();

protected:
    void initializeGL() override;
    void paintGL() override;
    void mousePressEvent(QMouseEvent*) override;
    void mouseReleaseEvent(QMouseEvent*) override;
    void mouseMoveEvent(QMouseEvent*) override;
    void wheelEvent(QWheelEvent*) override;
    void contextMenuEvent(QContextMenuEvent*) override;

private:
    struct TubeBuffer {
        QOpenGLBuffer vertices = QOpenGLBuffer(QOpenGLBuffer::VertexBuffer);
        QOpenGLBuffer indices = QOpenGLBuffer(QOpenGLBuffer::IndexBuffer);
        int count = 0;
    };

    struct MeshBuffer {
        QOpenGLBuffer vertices = QOpenGLBuffer(QOpenGLBuffer::VertexBuffer);
        int count = 0;
    };

    struct LabelEntry {
        int tag = 0;
        QVector3D position;
        QString text;
    };

    static const char* tubeVertexSource;
    static const char* tubeFragmentSource;
    static const char* pointVertexSource;
    static const char* pointFragmentSource;
    static const char* fillVertexSource;
    static const char* fillFragmentSource;
    static const char* shadowVertexSource;
    static const char* shadowFragmentSource;

    Database* model_ptr = nullptr;

    TubeBuffer m_grid_tubes;
    TubeBuffer m_axis_tubes;
    TubeBuffer m_brace_tubes;
    TubeBuffer m_beam_tubes;
    TubeBuffer m_bc_tubes;
    TubeBuffer m_load_tubes;
    MeshBuffer m_bc_fill_mesh;
    MeshBuffer m_brace_mesh;
    MeshBuffer m_beam_mesh;
    MeshBuffer m_wall_mesh;
    MeshBuffer m_ground_mesh;
    MeshBuffer m_node_points;
    MeshBuffer m_mass_points;

    std::unique_ptr<QOpenGLShaderProgram> m_tube_program = nullptr;
    std::unique_ptr<QOpenGLShaderProgram> m_point_program = nullptr;
    std::unique_ptr<QOpenGLShaderProgram> m_fill_program = nullptr;
    std::unique_ptr<QOpenGLShaderProgram> m_shadow_program = nullptr;
    std::unique_ptr<QOpenGLFramebufferObject> m_shadow_fbo = nullptr;

    int m_tube_mvp = -1;
    int m_tube_viewport = -1;
    int m_tube_width = -1;
    int m_tube_shaded = -1;
    int m_tube_fog_range = -1;
    int m_tube_fog_color = -1;
    int m_point_mvp = -1;
    int m_point_fog_range = -1;
    int m_point_fog_color = -1;
    int m_point_radius = -1;
    int m_point_proj_z_scale = -1;
    int m_point_proj_z_bias = -1;
    int m_fill_mvp = -1;
    int m_fill_fog_range = -1;
    int m_fill_fog_color = -1;
    int m_fill_alpha = -1;
    int m_fill_mode = -1;
    int m_fill_camera_pos = -1;
    int m_fill_light_dir = -1;
    int m_fill_shadow_matrix = -1;
    int m_fill_shadow_map = -1;
    int m_fill_shadow_texel = -1;
    int m_fill_shadows_enabled = -1;
    int m_fill_shadow_normal_offset = -1;
    int m_fill_specular = -1;
    int m_shadow_mvp = -1;

    QPoint m_last_pos;
    QPoint m_left_press_pos;
    QPoint m_right_press_pos;
    bool m_left_drag = false;
    bool m_right_drag = false;

    enum class ObjectType {
        None,
        Node,
        Element
    };

    struct PickedObject {
        ObjectType type = ObjectType::None;
        int tag = 0;
    };

    bool m_cache_valid = false;
    std::uint64_t m_cached_revision = 0;
    PlotColor m_cached_color;
    PlotSwitch m_cached_switch;
    int m_cached_grid_num = 0;
    float m_cached_axis = 0.f;
    float m_cached_grid = 0.f;
    float m_cached_bc = 0.f;
    float m_cached_load = 0.f;

    QVector3D m_scene_min;
    QVector3D m_scene_max;
    float m_scene_radius = 0.f;

    std::vector<LabelEntry> m_node_labels;
    std::vector<LabelEntry> m_element_labels;

    [[nodiscard]] bool cacheNeedsRebuild() const;
    void rebuildCache();
    void computeBounds(QVector3D&, QVector3D&, float&) const;
    void setPlane();
    void paintLabels();

    static void uploadTube(TubeBuffer&, const std::vector<GLfloat>&, const std::vector<GLuint>&);
    static void uploadMesh(MeshBuffer&, const std::vector<GLfloat>&, int components = 9);

    bool projectToScreen(const QVector3D&, QPointF&) const;

    [[nodiscard]] PickedObject pickObject(const QPoint&) const;
    void showContextMenu(const QPoint&, const PickedObject&);
    [[nodiscard]] QString describeNode(int) const;
    [[nodiscard]] QString describeElement(int) const;
};

#endif // MODELRENDERER_H
