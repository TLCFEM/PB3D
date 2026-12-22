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

// ReSharper disable CppClangTidyBugproneNarrowingConversions
#include "ModelRenderer.h"

#include <Database.h>
#include <QApplication>
#include <QContextMenuEvent>
#include <QDebug>
#include <QLabel>
#include <QMenu>
#include <QMouseEvent>
#include <QPainter>
#include <QVector2D>
#include <QWidgetAction>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace {
    bool pointInQuad(const QPointF& point, const std::array<QPointF, 4>& quad) {
        const auto cross = [](const QPointF& o, const QPointF& a, const QPointF& b) {
            return (a.x() - o.x()) * (b.y() - o.y()) - (a.y() - o.y()) * (b.x() - o.x());
        };

        bool has_positive = false;
        bool has_negative = false;
        for(auto i = 0; i < 4; ++i) {
            const auto area = cross(quad.at(i), quad.at((i + 1) % 4), point);
            if(area > 0.) has_positive = true;
            else if(area < 0.) has_negative = true;
            if(has_positive && has_negative) return false;
        }
        return true;
    }

    float pointSegmentDistanceSquared(const QPointF& point, const QPointF& a, const QPointF& b, float* segment_t = nullptr) {
        const auto dx = static_cast<float>(b.x() - a.x());
        const auto dy = static_cast<float>(b.y() - a.y());
        const auto px = static_cast<float>(point.x() - a.x());
        const auto py = static_cast<float>(point.y() - a.y());
        const auto length_squared = dx * dx + dy * dy;
        const auto t = length_squared > 1E-6f ? std::clamp((px * dx + py * dy) / length_squared, 0.f, 1.f) : 0.f;
        if(segment_t) *segment_t = t;
        const auto cx = px - t * dx;
        const auto cy = py - t * dy;
        return cx * cx + cy * cy;
    }

    bool computeBeamFrame(const QVector3D& a, const QVector3D& b, QVector3D& axis, QVector3D& side, QVector3D& vertical) {
        const auto delta = b - a;
        const auto length = delta.length();
        if(length < 1E-6f) return false;

        axis = delta / length;
        const auto up = QVector3D(0.f, 0.f, 1.f);
        side = std::fabs(QVector3D::dotProduct(axis, up)) > .99f ? QVector3D::crossProduct(QVector3D(0.f, 1.f, 0.f), axis) : QVector3D::crossProduct(up, axis);
        if(side.lengthSquared() < 1E-12f) return false;
        side.normalize();

        vertical = QVector3D::crossProduct(axis, side);
        if(vertical.lengthSquared() < 1E-12f) return false;
        vertical.normalize();

        return true;
    }

    bool getFrameSectionSize(const Database* model, const int section_tag, float& width, float& height) {
        if(!model) return false;

        const auto& section_pool = model->getFrameSectionPool();
        const auto it = section_pool.find(section_tag);
        if(it == section_pool.end() || it->second.parameter.size() < 4) return false;

        width = static_cast<float>(it->second.parameter.at(2));
        height = static_cast<float>(it->second.parameter.at(3));
        return std::isfinite(width) && std::isfinite(height) && width > 1E-6f && height > 1E-6f;
    }

    constexpr int shadow_map_size = 2048;

    QVector3D sceneLightDirection() { return QVector3D(-.45f, .60f, .75f).normalized(); }

    void appendSurfaceVertex(std::vector<GLfloat>& verts, const QVector3D& point, const QVector3D& normal, const float r, const float g, const float b) {
        verts.emplace_back(point.x());
        verts.emplace_back(point.y());
        verts.emplace_back(point.z());
        verts.emplace_back(normal.x());
        verts.emplace_back(normal.y());
        verts.emplace_back(normal.z());
        verts.emplace_back(r);
        verts.emplace_back(g);
        verts.emplace_back(b);
    }

    void appendBar(std::vector<GLfloat>& verts, const QVector3D& a, const QVector3D& b, const float width, const float height, const QColor& color) {
        QVector3D axis;
        QVector3D side;
        QVector3D vertical;
        if(!computeBeamFrame(a, b, axis, side, vertical)) return;

        const auto half_width = .5f * width;
        const auto half_height = .5f * height;
        const auto bevel = std::min(half_width, half_height) * .20f;

        // Chamfered rectangular cross-section so the beam edges catch light.
        const std::array<QVector2D, 8> profile = {
            QVector2D(half_width - bevel, -half_height),
            QVector2D(half_width, -half_height + bevel),
            QVector2D(half_width, half_height - bevel),
            QVector2D(half_width - bevel, half_height),
            QVector2D(-half_width + bevel, half_height),
            QVector2D(-half_width, half_height - bevel),
            QVector2D(-half_width, -half_height + bevel),
            QVector2D(-half_width + bevel, -half_height),
        };

        const auto to_world = [&](const QVector3D& origin, const QVector2D& offset) { return origin + side * offset.x() + vertical * offset.y(); };

        std::array<QVector3D, 8> start;
        std::array<QVector3D, 8> end;
        for(auto i = 0; i < 8; ++i) {
            start.at(i) = to_world(a, profile.at(i));
            end.at(i) = to_world(b, profile.at(i));
        }

        const auto r = static_cast<float>(color.redF());
        const auto g = static_cast<float>(color.greenF());
        const auto bl = static_cast<float>(color.blueF());

        for(auto i = 0; i < 8; ++i) {
            const auto j = (i + 1) % 8;
            const auto edge = profile.at(j) - profile.at(i);
            const QVector2D outward(edge.y(), -edge.x());
            if(outward.lengthSquared() < 1E-12f) continue;

            const auto local_normal = outward.normalized();
            const auto normal = side * local_normal.x() + vertical * local_normal.y();

            appendSurfaceVertex(verts, start.at(i), normal, r, g, bl);
            appendSurfaceVertex(verts, start.at(j), normal, r, g, bl);
            appendSurfaceVertex(verts, end.at(j), normal, r, g, bl);
            appendSurfaceVertex(verts, start.at(i), normal, r, g, bl);
            appendSurfaceVertex(verts, end.at(j), normal, r, g, bl);
            appendSurfaceVertex(verts, end.at(i), normal, r, g, bl);
        }

        const auto start_normal = -axis;
        const auto end_normal = axis;
        for(auto i = 1; i < 7; ++i) {
            appendSurfaceVertex(verts, start.at(0), start_normal, r, g, bl);
            appendSurfaceVertex(verts, start.at(i), start_normal, r, g, bl);
            appendSurfaceVertex(verts, start.at(i + 1), start_normal, r, g, bl);

            appendSurfaceVertex(verts, end.at(0), end_normal, r, g, bl);
            appendSurfaceVertex(verts, end.at(i), end_normal, r, g, bl);
            appendSurfaceVertex(verts, end.at(i + 1), end_normal, r, g, bl);
        }
    }
} // namespace

const char* ModelRenderer::tubeVertexSource = R"(#version 120
attribute vec3 a_start;
attribute vec3 a_end;
attribute vec3 a_color;
attribute float a_side;
attribute float a_along;

uniform mat4 u_mvp;
uniform vec2 u_viewport;
uniform float u_width;

varying vec3 v_color;
varying float v_side;
varying vec2 v_perp;
varying float v_depth;

void main() {
    vec4 clip_start = u_mvp * vec4(a_start, 1.0);
    vec4 clip_end = u_mvp * vec4(a_end, 1.0);

    // Clip the segment against the near plane before expanding it into a screen-space ribbon.
    float start_d = clip_start.z + clip_start.w;
    float end_d = clip_end.z + clip_end.w;
    if (start_d < 0.0 && end_d < 0.0) {
        gl_Position = vec4(2.0, 2.0, 2.0, 1.0);
        v_color = a_color;
        v_side = 0.0;
        v_perp = vec2(1.0, 0.0);
        v_depth = 0.0;
        return;
    }
    if (start_d < 0.0) clip_start = mix(clip_start, clip_end, start_d / (start_d - end_d));
    if (end_d < 0.0) clip_end = mix(clip_end, clip_start, end_d / (end_d - start_d));

    vec2 screen_start = (clip_start.xy / clip_start.w) * u_viewport;
    vec2 screen_end = (clip_end.xy / clip_end.w) * u_viewport;

    vec2 dir = screen_end - screen_start;
    float len = length(dir);
    if (len < 1e-4) {
        dir = vec2(1.0, 0.0);
    } else {
        dir /= len;
    }
    vec2 perp = vec2(-dir.y, dir.x);

    vec4 clip_pos = mix(clip_start, clip_end, a_along);
    vec2 offset_ndc = perp * (a_side * u_width * 0.5) * 2.0 / max(u_viewport, vec2(1.0));
    clip_pos.xy += offset_ndc * clip_pos.w;

    gl_Position = clip_pos;
    v_color = a_color;
    v_side = a_side;
    v_perp = perp;
    v_depth = clip_pos.w;
}
)";

const char* ModelRenderer::tubeFragmentSource = R"(#version 120
uniform float u_shaded;
uniform vec2 u_fog_range;
uniform vec3 u_fog_color;

varying vec3 v_color;
varying float v_side;
varying vec2 v_perp;
varying float v_depth;

void main() {
    float side = clamp(v_side, -1.0, 1.0);
    float edge = 1.0 - smoothstep(0.80, 1.0, abs(side));
    if (edge <= 0.001) discard;

    vec3 color = v_color;
    if (u_shaded > 0.5) {
        float z = sqrt(max(0.0, 1.0 - side * side));
        vec3 normal = normalize(vec3(v_perp * side, z));
        vec3 light = normalize(vec3(-0.45, 0.60, 0.75));
        vec3 half_vec = normalize(light + vec3(0.0, 0.0, 1.0));
        float diffuse = max(dot(normal, light), 0.0);
        float specular = pow(max(dot(normal, half_vec), 0.0), 36.0);
        color = v_color * (0.34 + 0.78 * diffuse) + vec3(1.0) * (0.55 * specular);
    }

    float fog = clamp((v_depth - u_fog_range.x) / max(u_fog_range.y - u_fog_range.x, 1e-4), 0.0, 1.0);
    fog = fog * fog * 0.55;
    color = mix(color, u_fog_color, fog);

    gl_FragColor = vec4(color, edge);
}
)";

const char* ModelRenderer::pointVertexSource = R"(#version 120
attribute vec3 a_position;
attribute vec3 a_color;

uniform mat4 u_mvp;
uniform float u_point_radius;

varying vec3 v_color;
varying float v_depth;
varying float v_clip_w;
varying float v_radius;

void main() {
    vec4 clip = u_mvp * vec4(a_position, 1.0);
    gl_Position = clip;
    v_color = a_color;
    v_depth = clip.w;
    v_clip_w = clip.w;
    v_radius = u_point_radius * clip.w;
}
)";

const char* ModelRenderer::pointFragmentSource = R"(#version 120
uniform vec2 u_fog_range;
uniform vec3 u_fog_color;
uniform float u_proj_z_scale;
uniform float u_proj_z_bias;

varying vec3 v_color;
varying float v_depth;
varying float v_clip_w;
varying float v_radius;

void main() {
    vec2 p = gl_PointCoord * 2.0 - 1.0;
    p.y = -p.y;
    float r = length(p);
    if (r > 1.0) discard;

    float z = sqrt(max(0.0, 1.0 - r * r));
    vec3 normal = normalize(vec3(p, z));
    vec3 light = normalize(vec3(-0.45, 0.60, 0.75));
    vec3 half_vec = normalize(light + vec3(0.0, 0.0, 1.0));
    float diffuse = max(dot(normal, light), 0.0);
    float specular = pow(max(dot(normal, half_vec), 0.0), 42.0);
    float rim = pow(1.0 - z, 2.5);

    vec3 color = v_color * (0.30 + 0.85 * diffuse + 0.25 * rim) + vec3(1.0) * (0.75 * specular);

    float fog = clamp((v_depth - u_fog_range.x) / max(u_fog_range.y - u_fog_range.x, 1e-4), 0.0, 1.0);
    fog = fog * fog * 0.55;
    color = mix(color, u_fog_color, fog);

    // Use the depth of the front hemisphere rather than the flat sprite plane,
    // so the ball occludes and is occluded like real spherical geometry.
    float view_z = -v_clip_w + z * v_radius;
    float clip_z = u_proj_z_scale * view_z + u_proj_z_bias;
    float ndc_z = clip_z / max(v_clip_w, 1e-6);
    gl_FragDepth = clamp(ndc_z * 0.5 + 0.5, 0.0, 1.0);

    float alpha = 1.0 - smoothstep(0.84, 1.0, r);
    gl_FragColor = vec4(color, alpha);
}
)";

const char* ModelRenderer::fillVertexSource = R"(#version 120
attribute vec3 a_position;
attribute vec3 a_normal;
attribute vec3 a_color;

uniform mat4 u_mvp;
uniform mat4 u_shadow_matrix;
uniform float u_shadow_normal_offset;

varying vec3 v_color;
varying vec3 v_normal;
varying vec3 v_world_pos;
varying float v_depth;
varying vec4 v_shadow_coord;

void main() {
    vec4 clip = u_mvp * vec4(a_position, 1.0);
    gl_Position = clip;
    v_color = a_color;
    v_normal = a_normal;
    v_world_pos = a_position;
    v_depth = clip.w;
    v_shadow_coord = u_shadow_matrix * vec4(a_position + a_normal * u_shadow_normal_offset, 1.0);
}
)";

const char* ModelRenderer::fillFragmentSource = R"(#version 120
uniform vec2 u_fog_range;
uniform vec3 u_fog_color;
uniform float u_alpha;
uniform float u_mode;
uniform vec3 u_camera_pos;
uniform vec3 u_light_dir;
uniform sampler2D u_shadow_map;
uniform vec2 u_shadow_texel;
uniform float u_shadows_enabled;
uniform float u_specular;

varying vec3 v_color;
varying vec3 v_normal;
varying vec3 v_world_pos;
varying float v_depth;
varying vec4 v_shadow_coord;

float unpack_depth(vec4 rgba) {
    return dot(rgba, vec4(1.0, 1.0 / 255.0, 1.0 / 65025.0, 1.0 / 16581375.0));
}

float shadow_visibility(vec4 shadow_coord, float bias) {
    if (u_shadows_enabled < 0.5) return 1.0;

    vec3 projected = shadow_coord.xyz / shadow_coord.w;
    if (projected.x < 0.0 || projected.x > 1.0 ||
        projected.y < 0.0 || projected.y > 1.0 ||
        projected.z < 0.0 || projected.z > 1.0) return 1.0;

    float lit = 0.0;
    for (int x = -1; x <= 1; ++x) {
        for (int y = -1; y <= 1; ++y) {
            vec2 uv = projected.xy + vec2(float(x), float(y)) * u_shadow_texel;
            float occluder = unpack_depth(texture2D(u_shadow_map, uv));
            lit += (projected.z - bias <= occluder) ? 1.0 : 0.0;
        }
    }
    return lit / 9.0;
}

float shadow_visibility_soft(vec4 shadow_coord, float bias) {
    if (u_shadows_enabled < 0.5) return 1.0;

    vec3 projected = shadow_coord.xyz / shadow_coord.w;
    if (projected.x < 0.0 || projected.x > 1.0 ||
        projected.y < 0.0 || projected.y > 1.0 ||
        projected.z < 0.0 || projected.z > 1.0) return 1.0;

    float lit = 0.0;
    for (int x = -2; x <= 2; ++x) {
        for (int y = -2; y <= 2; ++y) {
            vec2 uv = projected.xy + vec2(float(x), float(y)) * u_shadow_texel;
            float occluder = unpack_depth(texture2D(u_shadow_map, uv));
            lit += (projected.z - bias <= occluder) ? 1.0 : 0.0;
        }
    }
    return lit / 25.0;
}

void main() {
    if (u_mode > 0.5) {
        float visibility = shadow_visibility_soft(v_shadow_coord, 0.00004);
        gl_FragColor = vec4(v_color, (1.0 - visibility) * u_alpha);
        return;
    }

    vec3 normal = normalize(v_normal);
    vec3 view_dir = normalize(u_camera_pos - v_world_pos);
    if (dot(normal, view_dir) < 0.0) normal = -normal;

    vec3 light_dir = normalize(u_light_dir);
    vec3 fill_dir = normalize(vec3(0.58, -0.38, 0.42));
    float diffuse = max(dot(normal, light_dir), 0.0);
    float fill = max(dot(normal, fill_dir), 0.0);
    float sky = 0.5 + 0.5 * normal.z;
    float visibility = shadow_visibility(v_shadow_coord, 0.00035 + 0.0011 * (1.0 - diffuse));

    vec3 ambient = mix(vec3(0.30, 0.28, 0.26), vec3(0.45, 0.49, 0.55), sky);
    vec3 color = v_color * (ambient + vec3(1.0, 0.96, 0.88) * (0.75 * diffuse * visibility) + vec3(0.40, 0.48, 0.60) * (0.20 * fill));

    float rim = pow(1.0 - max(dot(normal, view_dir), 0.0), 3.0);
    vec3 half_vec = normalize(light_dir + view_dir);
    float specular = pow(max(dot(normal, half_vec), 0.0), 38.0) * visibility;
    color += vec3(1.0, 0.97, 0.90) * (u_specular * specular);
    color += vec3(0.58, 0.70, 0.88) * (u_specular * 0.30 * rim);

    float fog = clamp((v_depth - u_fog_range.x) / max(u_fog_range.y - u_fog_range.x, 1e-4), 0.0, 1.0);
    fog = fog * fog * 0.55;
    color = mix(color, u_fog_color, fog);

    gl_FragColor = vec4(color, u_alpha);
}
)";

const char* ModelRenderer::shadowVertexSource = R"(#version 120
attribute vec3 a_position;
uniform mat4 u_light_mvp;

void main() { gl_Position = u_light_mvp * vec4(a_position, 1.0); }
)";

const char* ModelRenderer::shadowFragmentSource = R"(#version 120
vec4 pack_depth(float depth) {
    vec4 enc = vec4(1.0, 255.0, 65025.0, 16581375.0) * depth;
    enc = fract(enc);
    enc -= enc.yzww * vec4(1.0 / 255.0, 1.0 / 255.0, 1.0 / 255.0, 0.0);
    return enc;
}

void main() { gl_FragColor = pack_depth(gl_FragCoord.z); }
)";

bool ModelRenderer::projectToScreen(const QVector3D& position, QPointF& screen_pos) const {
    const auto clip_pos = current_trans * QVector4D(position.x(), position.y(), position.z(), 1.);

    if(clip_pos.w() <= 1E-6f) return false;

    const auto norm_x = clip_pos.x() / clip_pos.w();
    const auto norm_y = clip_pos.y() / clip_pos.w();
    const auto norm_z = clip_pos.z() / clip_pos.w();

    if(norm_z > 1.f || norm_z < -1.f) return false;

    screen_pos = QPointF((.5f + .5f * norm_x) * static_cast<float>(width()), (.5f - .5f * norm_y) * static_cast<float>(height()));

    return true;
}

void ModelRenderer::setModel(Database* ptr) {
    model_ptr = ptr;
    m_cache_valid = false;
}

void ModelRenderer::computeBounds(QVector3D& min_pos, QVector3D& max_pos, float& radius) const {
    min_pos = QVector3D(std::numeric_limits<float>::max(), std::numeric_limits<float>::max(), std::numeric_limits<float>::max());
    max_pos = QVector3D(std::numeric_limits<float>::lowest(), std::numeric_limits<float>::lowest(), std::numeric_limits<float>::lowest());
    radius = 0.f;

    if(!model_ptr) return;

    const auto& node_pool = model_ptr->getNodePool();
    if(node_pool.empty()) {
        min_pos = max_pos = QVector3D(0.f, 0.f, 0.f);
        return;
    }

    for(const auto& [fst, snd] : node_pool) {
        min_pos.setX(std::min(min_pos.x(), snd.position.x()));
        min_pos.setY(std::min(min_pos.y(), snd.position.y()));
        min_pos.setZ(std::min(min_pos.z(), snd.position.z()));
        max_pos.setX(std::max(max_pos.x(), snd.position.x()));
        max_pos.setY(std::max(max_pos.y(), snd.position.y()));
        max_pos.setZ(std::max(max_pos.z(), snd.position.z()));
    }

    radius = .5f * (max_pos - min_pos).length();
}

void ModelRenderer::resetView() {
    View = PlotView();

    if(!model_ptr || model_ptr->getNodePool().empty()) {
        update();
        return;
    }

    QVector3D min_pos;
    QVector3D max_pos;
    float bounds_radius = 0.f;
    computeBounds(min_pos, max_pos, bounds_radius);

    const auto center = .5f * (min_pos + max_pos);
    const auto radius = std::max(bounds_radius, 1E-3f);

    const auto vfov = std::max(static_cast<float>(View.FOV), 1.f) * 3.14159265358979323846f / 180.f;
    const auto aspect = height() > 0 ? static_cast<float>(width()) / static_cast<float>(height()) : 1.f;
    const auto hfov = 2.f * std::atan(std::tan(vfov * .5f) * aspect);
    const auto dist = 1.15f * std::max(radius / std::tan(vfov * .5f), radius / std::tan(hfov * .5f));

    View.XT = center.x();
    View.YT = center.y();
    View.ZC = center.z();
    View.ZT = -dist;

    update();
}

bool ModelRenderer::cacheNeedsRebuild() const {
    if(!m_cache_valid || !model_ptr) return true;
    if(m_cached_revision != model_ptr->getRevision()) return true;

    const auto& c = Color;
    const auto& oc = m_cached_color;
    if(!(c.BG == oc.BG && c.NODE == oc.NODE && c.MASS == oc.MASS && c.FRAME == oc.FRAME &&
         c.HL == oc.HL && c.GRID == oc.GRID && c.BC == oc.BC && c.LOAD == oc.LOAD &&
         c.BRACE == oc.BRACE && c.WALL == oc.WALL))
        return true;

    // These switches change which element geometry and labels are generated.
    const auto& s = Switch;
    const auto& os = m_cached_switch;
    if(s.FRAME != os.FRAME || s.BRACE != os.BRACE || s.WALL != os.WALL) return true;

    return m_cached_grid_num != Size.GRID_NUM || m_cached_axis != Size.AXIS || m_cached_grid != Size.GRID ||
           m_cached_bc != Size.BC || m_cached_load != Size.LOAD;
}

void ModelRenderer::uploadTube(TubeBuffer& buffer, const std::vector<GLfloat>& verts, const std::vector<GLuint>& indices) {
    buffer.count = static_cast<int>(indices.size());
    if(indices.empty()) return;

    buffer.vertices.bind();
    buffer.vertices.allocate(verts.data(), static_cast<int>(verts.size() * sizeof(GLfloat)));
    buffer.vertices.release();

    buffer.indices.bind();
    buffer.indices.allocate(indices.data(), static_cast<int>(indices.size() * sizeof(GLuint)));
    buffer.indices.release();
}

void ModelRenderer::uploadMesh(MeshBuffer& buffer, const std::vector<GLfloat>& verts, const int components) {
    buffer.count = static_cast<int>(verts.size() / components);
    if(buffer.count == 0) return;

    buffer.vertices.bind();
    buffer.vertices.allocate(verts.data(), static_cast<int>(verts.size() * sizeof(GLfloat)));
    buffer.vertices.release();
}

void ModelRenderer::rebuildCache() {
    computeBounds(m_scene_min, m_scene_max, m_scene_radius);

    std::vector<GLfloat> grid_verts, axis_verts, brace_tube_verts, beam_tube_verts, bc_verts, load_verts;
    std::vector<GLuint> grid_idx, axis_idx, brace_tube_idx, beam_tube_idx, bc_idx, load_idx;
    std::vector<GLfloat> bc_fill_verts, brace_bar_verts, beam_bar_verts, wall_verts, ground_verts, node_verts, mass_verts;

    const auto append_tube = [](std::vector<GLfloat>& verts, std::vector<GLuint>& indices, const QVector3D& a, const QVector3D& b, const QColor& color, const float brightness = 1.f) {
        if((b - a).lengthSquared() < static_cast<float>(1E-12)) return;

        const auto base = static_cast<GLuint>(verts.size() / 11);
        const auto r = static_cast<float>(color.redF()) * brightness;
        const auto g = static_cast<float>(color.greenF()) * brightness;
        const auto bl = static_cast<float>(color.blueF()) * brightness;

        const auto push = [&](const float side, const float along) {
            verts.emplace_back(a.x());
            verts.emplace_back(a.y());
            verts.emplace_back(a.z());
            verts.emplace_back(b.x());
            verts.emplace_back(b.y());
            verts.emplace_back(b.z());
            verts.emplace_back(r);
            verts.emplace_back(g);
            verts.emplace_back(bl);
            verts.emplace_back(side);
            verts.emplace_back(along);
        };

        push(-1.f, 0.f);
        push(1.f, 0.f);
        push(-1.f, 1.f);
        push(1.f, 1.f);

        indices.emplace_back(base);
        indices.emplace_back(base + 1);
        indices.emplace_back(base + 2);
        indices.emplace_back(base + 2);
        indices.emplace_back(base + 1);
        indices.emplace_back(base + 3);
    };

    // Ground grid
    if(Size.GRID_NUM > 0 && Size.GRID > 0.f) {
        const auto limit = Size.GRID_NUM / 2;
        const auto bound = static_cast<float>(limit) * Size.GRID;
        const auto lines = static_cast<std::size_t>(limit) * 2 + 1;
        grid_verts.reserve(lines * 2 * 4 * 11);
        grid_idx.reserve(lines * 2 * 6);

        for(auto I = -limit; I <= limit; ++I) {
            const auto edge = static_cast<float>(I) * Size.GRID;
            append_tube(grid_verts, grid_idx, QVector3D(edge, -bound, 0.f), QVector3D(edge, bound, 0.f), Color.GRID, .95f);
            append_tube(grid_verts, grid_idx, QVector3D(-bound, edge, 0.f), QVector3D(bound, edge, 0.f), Color.GRID, .95f);
        }
    }

    // Coordinate axes
    {
        const auto axis = std::max(Size.AXIS, 1.f);
        append_tube(axis_verts, axis_idx, QVector3D(-axis, 0.f, 0.f), QVector3D(axis, 0.f, 0.f), QColor(219, 68, 62));
        append_tube(axis_verts, axis_idx, QVector3D(0.f, -axis, 0.f), QVector3D(0.f, axis, 0.f), QColor(52, 168, 83));
        append_tube(axis_verts, axis_idx, QVector3D(0.f, 0.f, -axis), QVector3D(0.f, 0.f, axis), QColor(59, 130, 246));
    }

    const auto& node_pool = model_ptr->getNodePool();
    const auto& element_pool = model_ptr->getElementPool();

    // Walls are represented by their two diagonal nodes and a local orientation.
    // Expand each diagonal into the rectangular shear panel it describes.
    const auto append_wall_panel = [&](const QVector3D& a, const QVector3D& b, const int orient, const QColor& color) {
        QVector3D p0;
        QVector3D p1;
        QVector3D p2;
        QVector3D p3;

        if(orient == 1) {
            const auto y = a.y();
            p0 = QVector3D(a.x(), y, a.z());
            p1 = QVector3D(b.x(), y, a.z());
            p2 = QVector3D(b.x(), y, b.z());
            p3 = QVector3D(a.x(), y, b.z());
        }
        else {
            const auto x = a.x();
            p0 = QVector3D(x, a.y(), a.z());
            p1 = QVector3D(x, b.y(), a.z());
            p2 = QVector3D(x, b.y(), b.z());
            p3 = QVector3D(x, a.y(), b.z());
        }

        const auto normal = QVector3D::crossProduct(p1 - p0, p3 - p0);
        if(normal.lengthSquared() < 1E-12f) return;

        const auto n = normal.normalized();
        const auto r = static_cast<float>(color.redF());
        const auto g = static_cast<float>(color.greenF());
        const auto bl = static_cast<float>(color.blueF());

        appendSurfaceVertex(wall_verts, p0, n, r, g, bl);
        appendSurfaceVertex(wall_verts, p1, n, r, g, bl);
        appendSurfaceVertex(wall_verts, p2, n, r, g, bl);
        appendSurfaceVertex(wall_verts, p0, n, r, g, bl);
        appendSurfaceVertex(wall_verts, p2, n, r, g, bl);
        appendSurfaceVertex(wall_verts, p3, n, r, g, bl);
    };

    // Elements
    brace_tube_verts.reserve(element_pool.size() * 44);
    brace_tube_idx.reserve(element_pool.size() * 6);
    beam_tube_verts.reserve(element_pool.size() * 44);
    beam_tube_idx.reserve(element_pool.size() * 6);
    brace_bar_verts.reserve(element_pool.size() * 760);
    beam_bar_verts.reserve(element_pool.size() * 760);
    wall_verts.reserve(element_pool.size() * 60);

    for(const auto& [fst, snd] : element_pool) {
        if(snd.type == Database::Element::Type::Wall && !Switch.WALL) continue;
        if(snd.type == Database::Element::Type::Frame && !Switch.FRAME) continue;
        if(snd.type == Database::Element::Type::Brace && !Switch.BRACE) continue;
        if(snd.encoding.size() < 2) continue;

        const auto it_a = node_pool.find(snd.encoding.at(0));
        const auto it_b = node_pool.find(snd.encoding.at(1));
        if(it_a == node_pool.end() || it_b == node_pool.end()) continue;

        QColor color = Color.FRAME;
        if(snd.highlighted)
            color = Color.HL;
        else if(snd.type == Database::Element::Type::Wall)
            color = Color.WALL;
        else if(snd.type == Database::Element::Type::Brace)
            color = Color.BRACE;

        if(snd.type == Database::Element::Type::Wall) {
            append_wall_panel(it_a->second.position, it_b->second.position, snd.orient, color);
            continue;
        }

        const auto is_brace = snd.type == Database::Element::Type::Brace;
        auto& tube_verts = is_brace ? brace_tube_verts : beam_tube_verts;
        auto& tube_idx = is_brace ? brace_tube_idx : beam_tube_idx;
        auto& bar_verts = is_brace ? brace_bar_verts : beam_bar_verts;

        float section_width = 0.f;
        float section_height = 0.f;
        if(getFrameSectionSize(model_ptr, snd.section_tag, section_width, section_height)) {
            appendBar(bar_verts, it_a->second.position, it_b->second.position, section_width, section_height, color);
            continue;
        }

        append_tube(tube_verts, tube_idx, it_a->second.position, it_b->second.position, color);
    }

    // Boundary conditions
    const auto add_bc_loop = [&](const std::array<QVector3D, 4>& c) {
        for(auto I = 0; I < 4; ++I) append_tube(bc_verts, bc_idx, c.at(I), c.at((I + 1) % 4), Color.BC);
    };
    const auto add_bc_fill = [&](const std::array<QVector3D, 4>& c) {
        const auto normal = QVector3D::crossProduct(c.at(1) - c.at(0), c.at(3) - c.at(0));
        if(normal.lengthSquared() < 1E-12f) return;

        const auto n = normal.normalized();
        const auto r = static_cast<float>(Color.BC.redF());
        const auto g = static_cast<float>(Color.BC.greenF());
        const auto bl = static_cast<float>(Color.BC.blueF());

        appendSurfaceVertex(bc_fill_verts, c.at(0), n, r, g, bl);
        appendSurfaceVertex(bc_fill_verts, c.at(1), n, r, g, bl);
        appendSurfaceVertex(bc_fill_verts, c.at(2), n, r, g, bl);
        appendSurfaceVertex(bc_fill_verts, c.at(0), n, r, g, bl);
        appendSurfaceVertex(bc_fill_verts, c.at(2), n, r, g, bl);
        appendSurfaceVertex(bc_fill_verts, c.at(3), n, r, g, bl);
    };

    const auto& bc_size = Size.BC;
    for(const auto& [fst, snd] : node_pool) {
        const auto& f = snd.fixity;
        const auto& p = snd.position;
        const auto x = p.x();
        const auto y = p.y();
        const auto z = p.z();

        const std::array<QVector3D, 4> fix_x = {QVector3D(x, y - bc_size, z - bc_size), QVector3D(x, y + bc_size, z - bc_size), QVector3D(x, y + bc_size, z + bc_size), QVector3D(x, y - bc_size, z + bc_size)};
        const std::array<QVector3D, 4> fix_y = {QVector3D(x - bc_size, y, z - bc_size), QVector3D(x + bc_size, y, z - bc_size), QVector3D(x + bc_size, y, z + bc_size), QVector3D(x - bc_size, y, z + bc_size)};
        const std::array<QVector3D, 4> fix_z = {QVector3D(x - bc_size, y - bc_size, z), QVector3D(x - bc_size, y + bc_size, z), QVector3D(x + bc_size, y + bc_size, z), QVector3D(x + bc_size, y - bc_size, z)};
        const std::array<QVector3D, 4> fix_rx = {QVector3D(x, y - bc_size, z), QVector3D(x, y, z + bc_size), QVector3D(x, y + bc_size, z), QVector3D(x, y, z - bc_size)};
        const std::array<QVector3D, 4> fix_ry = {QVector3D(x - bc_size, y, z), QVector3D(x, y, z + bc_size), QVector3D(x + bc_size, y, z), QVector3D(x, y, z - bc_size)};
        const std::array<QVector3D, 4> fix_rz = {QVector3D(x - bc_size, y, z), QVector3D(x, y + bc_size, z), QVector3D(x + bc_size, y, z), QVector3D(x, y - bc_size, z)};

        if(f.at(0) && f.at(3)) {
            add_bc_fill(fix_x);
            add_bc_loop(fix_x);
        }
        else if(f.at(0))
            add_bc_loop(fix_x);
        else if(f.at(3))
            add_bc_loop(fix_rx);

        if(f.at(1) && f.at(4)) {
            add_bc_fill(fix_y);
            add_bc_loop(fix_y);
        }
        else if(f.at(1))
            add_bc_loop(fix_y);
        else if(f.at(4))
            add_bc_loop(fix_ry);

        if(f.at(2) && f.at(5)) {
            add_bc_fill(fix_z);
            add_bc_loop(fix_z);
        }
        else if(f.at(2))
            add_bc_loop(fix_z);
        else if(f.at(5))
            add_bc_loop(fix_rz);
    }

    // Loads
    const auto add_load_path = [&](const std::array<QVector3D, 8>& pts) {
        for(auto I = 0; I < 7; ++I) append_tube(load_verts, load_idx, pts.at(I), pts.at(I + 1), Color.LOAD);
    };

    const auto& load_size = Size.LOAD;
    for(const auto& [fst, snd] : node_pool) {
        const auto& p = snd.position;
        const auto x = p.x();
        const auto y = p.y();
        const auto z = p.z();

        if(snd.load.at(0) != 0.f) {
            const auto size = snd.load.at(0) > 0.f ? -load_size : load_size;
            const auto size_2 = 2 * size;
            const auto size_6 = 6 * size;
            add_load_path({QVector3D(x + size_6, y, z), QVector3D(x, y, z), QVector3D(x + size_2, y + size, z), QVector3D(x + size_2, y - size, z), QVector3D(x, y, z), QVector3D(x + size_2, y, z + size), QVector3D(x + size_2, y, z - size), QVector3D(x, y, z)});
        }
        if(snd.load.at(1) != 0.f) {
            const auto size = snd.load.at(1) > 0.f ? -load_size : load_size;
            const auto size_2 = 2 * size;
            const auto size_6 = 6 * size;
            add_load_path({QVector3D(x, y + size_6, z), QVector3D(x, y, z), QVector3D(x + size, y + size_2, z), QVector3D(x - size, y + size_2, z), QVector3D(x, y, z), QVector3D(x, y + size_2, z + size), QVector3D(x, y + size_2, z - size), QVector3D(x, y, z)});
        }
        if(snd.load.at(2) != 0.f) {
            const auto size = snd.load.at(2) > 0.f ? -load_size : load_size;
            const auto size_2 = 2 * size;
            const auto size_6 = 6 * size;
            add_load_path({QVector3D(x, y, z + size_6), QVector3D(x, y, z), QVector3D(x, y + size, z + size_2), QVector3D(x, y - size, z + size_2), QVector3D(x, y, z), QVector3D(x + size, y, z + size_2), QVector3D(x - size, y, z + size_2), QVector3D(x, y, z)});
        }
    }

    // Nodes and masses
    node_verts.reserve(node_pool.size() * 6);
    mass_verts.reserve(node_pool.size() * 6);
    m_node_labels.clear();
    m_node_labels.reserve(node_pool.size());

    for(const auto& [fst, snd] : node_pool) {
        const auto& c = snd.highlighted ? Color.HL : Color.NODE;
        node_verts.emplace_back(snd.position.x());
        node_verts.emplace_back(snd.position.y());
        node_verts.emplace_back(snd.position.z());
        node_verts.emplace_back(c.redF());
        node_verts.emplace_back(c.greenF());
        node_verts.emplace_back(c.blueF());

        if(snd.mass > 0.) {
            mass_verts.emplace_back(snd.position.x());
            mass_verts.emplace_back(snd.position.y());
            mass_verts.emplace_back(snd.position.z());
            mass_verts.emplace_back(Color.MASS.redF());
            mass_verts.emplace_back(Color.MASS.greenF());
            mass_verts.emplace_back(Color.MASS.blueF());
        }

        m_node_labels.push_back({fst, snd.position, QString::number(fst)});
    }
    std::sort(m_node_labels.begin(), m_node_labels.end(), [](const LabelEntry& a, const LabelEntry& b) { return a.tag < b.tag; });

    // Element labels
    m_element_labels.clear();
    m_element_labels.reserve(element_pool.size());

    for(const auto& [fst, snd] : element_pool) {
        if(snd.type == Database::Element::Type::Wall && !Switch.WALL) continue;
        if(snd.type == Database::Element::Type::Frame && !Switch.FRAME) continue;
        if(snd.type == Database::Element::Type::Brace && !Switch.BRACE) continue;

        QVector3D position(0.f, 0.f, 0.f);
        auto counter = 0.f;
        for(const auto I : snd.encoding) {
            const auto it = node_pool.find(I);
            if(it == node_pool.end()) continue;
            position += it->second.position;
            counter += 1.f;
        }
        if(counter > 0.f) m_element_labels.push_back({fst, position / counter, QString::number(fst)});
    }
    std::sort(m_element_labels.begin(), m_element_labels.end(), [](const LabelEntry& a, const LabelEntry& b) { return a.tag < b.tag; });

    // Transparent ground plane that only shows the projected shadows.
    if(!node_pool.empty()) {
        const auto center = .5f * (m_scene_min + m_scene_max);
        const auto half_extent = std::max(m_scene_radius * 1.8f, 1.f);
        const auto ground_z = -std::max(m_scene_radius * .001f, 1E-3f);
        const QVector3D p0(center.x() - half_extent, center.y() - half_extent, ground_z);
        const QVector3D p1(center.x() + half_extent, center.y() - half_extent, ground_z);
        const QVector3D p2(center.x() + half_extent, center.y() + half_extent, ground_z);
        const QVector3D p3(center.x() - half_extent, center.y() + half_extent, ground_z);
        const QVector3D zero_normal(0.f, 0.f, 0.f);
        const QColor shadow_color(15, 23, 42);
        const auto r = static_cast<float>(shadow_color.redF());
        const auto g = static_cast<float>(shadow_color.greenF());
        const auto bl = static_cast<float>(shadow_color.blueF());

        appendSurfaceVertex(ground_verts, p0, zero_normal, r, g, bl);
        appendSurfaceVertex(ground_verts, p1, zero_normal, r, g, bl);
        appendSurfaceVertex(ground_verts, p2, zero_normal, r, g, bl);
        appendSurfaceVertex(ground_verts, p0, zero_normal, r, g, bl);
        appendSurfaceVertex(ground_verts, p2, zero_normal, r, g, bl);
        appendSurfaceVertex(ground_verts, p3, zero_normal, r, g, bl);
    }

    uploadTube(m_grid_tubes, grid_verts, grid_idx);
    uploadTube(m_axis_tubes, axis_verts, axis_idx);
    uploadTube(m_brace_tubes, brace_tube_verts, brace_tube_idx);
    uploadTube(m_beam_tubes, beam_tube_verts, beam_tube_idx);
    uploadTube(m_bc_tubes, bc_verts, bc_idx);
    uploadTube(m_load_tubes, load_verts, load_idx);
    uploadMesh(m_bc_fill_mesh, bc_fill_verts);
    uploadMesh(m_brace_mesh, brace_bar_verts);
    uploadMesh(m_beam_mesh, beam_bar_verts);
    uploadMesh(m_wall_mesh, wall_verts);
    uploadMesh(m_ground_mesh, ground_verts);
    uploadMesh(m_node_points, node_verts, 6);
    uploadMesh(m_mass_points, mass_verts, 6);

    m_cached_revision = model_ptr->getRevision();
    m_cached_color = Color;
    m_cached_switch = Switch;
    m_cached_grid_num = Size.GRID_NUM;
    m_cached_axis = Size.AXIS;
    m_cached_grid = Size.GRID;
    m_cached_bc = Size.BC;
    m_cached_load = Size.LOAD;
    m_cache_valid = true;
}

void ModelRenderer::initializeGL() {
    initializeOpenGLFunctions();

    glEnable(GL_DEPTH_TEST);
    glDepthFunc(GL_LEQUAL);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
#ifdef GL_POINT_SPRITE
    glEnable(GL_POINT_SPRITE);
#endif

    const auto make_program = [](const char* vs, const char* fs) {
        auto program = std::make_unique<QOpenGLShaderProgram>();
        if(!program->addShaderFromSourceCode(QOpenGLShader::Vertex, vs)) qWarning() << program->log();
        if(!program->addShaderFromSourceCode(QOpenGLShader::Fragment, fs)) qWarning() << program->log();
        return program;
    };

    m_tube_program = make_program(tubeVertexSource, tubeFragmentSource);
    m_tube_program->bindAttributeLocation("a_start", 0);
    m_tube_program->bindAttributeLocation("a_end", 1);
    m_tube_program->bindAttributeLocation("a_color", 2);
    m_tube_program->bindAttributeLocation("a_side", 3);
    m_tube_program->bindAttributeLocation("a_along", 4);
    if(!m_tube_program->link()) qWarning() << m_tube_program->log();

    m_point_program = make_program(pointVertexSource, pointFragmentSource);
    m_point_program->bindAttributeLocation("a_position", 0);
    m_point_program->bindAttributeLocation("a_color", 1);
    if(!m_point_program->link()) qWarning() << m_point_program->log();

    m_fill_program = make_program(fillVertexSource, fillFragmentSource);
    m_fill_program->bindAttributeLocation("a_position", 0);
    m_fill_program->bindAttributeLocation("a_normal", 1);
    m_fill_program->bindAttributeLocation("a_color", 2);
    if(!m_fill_program->link()) qWarning() << m_fill_program->log();

    m_shadow_program = make_program(shadowVertexSource, shadowFragmentSource);
    m_shadow_program->bindAttributeLocation("a_position", 0);
    if(!m_shadow_program->link()) qWarning() << m_shadow_program->log();

    m_tube_mvp = m_tube_program->uniformLocation("u_mvp");
    m_tube_viewport = m_tube_program->uniformLocation("u_viewport");
    m_tube_width = m_tube_program->uniformLocation("u_width");
    m_tube_shaded = m_tube_program->uniformLocation("u_shaded");
    m_tube_fog_range = m_tube_program->uniformLocation("u_fog_range");
    m_tube_fog_color = m_tube_program->uniformLocation("u_fog_color");

    m_point_mvp = m_point_program->uniformLocation("u_mvp");
    m_point_fog_range = m_point_program->uniformLocation("u_fog_range");
    m_point_fog_color = m_point_program->uniformLocation("u_fog_color");
    m_point_radius = m_point_program->uniformLocation("u_point_radius");
    m_point_proj_z_scale = m_point_program->uniformLocation("u_proj_z_scale");
    m_point_proj_z_bias = m_point_program->uniformLocation("u_proj_z_bias");

    m_fill_mvp = m_fill_program->uniformLocation("u_mvp");
    m_fill_fog_range = m_fill_program->uniformLocation("u_fog_range");
    m_fill_fog_color = m_fill_program->uniformLocation("u_fog_color");
    m_fill_alpha = m_fill_program->uniformLocation("u_alpha");
    m_fill_mode = m_fill_program->uniformLocation("u_mode");
    m_fill_camera_pos = m_fill_program->uniformLocation("u_camera_pos");
    m_fill_light_dir = m_fill_program->uniformLocation("u_light_dir");
    m_fill_shadow_matrix = m_fill_program->uniformLocation("u_shadow_matrix");
    m_fill_shadow_map = m_fill_program->uniformLocation("u_shadow_map");
    m_fill_shadow_texel = m_fill_program->uniformLocation("u_shadow_texel");
    m_fill_shadows_enabled = m_fill_program->uniformLocation("u_shadows_enabled");
    m_fill_shadow_normal_offset = m_fill_program->uniformLocation("u_shadow_normal_offset");
    m_fill_specular = m_fill_program->uniformLocation("u_specular");
    m_shadow_mvp = m_shadow_program->uniformLocation("u_light_mvp");

    m_shadow_fbo.reset();
    if(QOpenGLFramebufferObject::hasOpenGLFramebufferObjects()) {
        QOpenGLFramebufferObjectFormat format;
        format.setAttachment(QOpenGLFramebufferObject::CombinedDepthStencil);
        format.setInternalTextureFormat(GL_RGBA8);
        format.setSamples(0);
        auto fbo = std::make_unique<QOpenGLFramebufferObject>(shadow_map_size, shadow_map_size, format);
        if(fbo->isValid()) {
            glBindTexture(GL_TEXTURE_2D, fbo->texture());
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
            glBindTexture(GL_TEXTURE_2D, 0);
            m_shadow_fbo = std::move(fbo);
        }
        else
            qWarning() << "PB3D: shadow framebuffer is unavailable";
    }
    glBindFramebuffer(GL_FRAMEBUFFER, defaultFramebufferObject());

    const auto init_tube = [](TubeBuffer& b) {
        b.vertices.create();
        b.vertices.setUsagePattern(QOpenGLBuffer::StaticDraw);
        b.indices.create();
        b.indices.setUsagePattern(QOpenGLBuffer::StaticDraw);
    };
    const auto init_mesh = [](MeshBuffer& b) {
        b.vertices.create();
        b.vertices.setUsagePattern(QOpenGLBuffer::StaticDraw);
    };

    init_tube(m_grid_tubes);
    init_tube(m_axis_tubes);
    init_tube(m_brace_tubes);
    init_tube(m_beam_tubes);
    init_tube(m_bc_tubes);
    init_tube(m_load_tubes);
    init_mesh(m_bc_fill_mesh);
    init_mesh(m_brace_mesh);
    init_mesh(m_beam_mesh);
    init_mesh(m_wall_mesh);
    init_mesh(m_ground_mesh);
    init_mesh(m_node_points);
    init_mesh(m_mass_points);
}

void ModelRenderer::paintGL() {
    if(!model_ptr) {
        glClearColor(Color.BG.redF(), Color.BG.greenF(), Color.BG.blueF(), 1.f);
        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
        return;
    }

    if(cacheNeedsRebuild()) rebuildCache();

    setPlane();
    current_trans = getTransformation();
    const auto view_matrix = getViewTransformation();
    const auto camera_world = view_matrix.inverted().map(QVector3D(0.f, 0.f, 0.f));
    const auto light_direction = sceneLightDirection();

    GLint viewport[4] = {0, 0, 1, 1};
    glGetIntegerv(GL_VIEWPORT, viewport);
    const auto viewport_w = static_cast<float>(std::max(1, viewport[2]));
    const auto viewport_h = static_cast<float>(std::max(1, viewport[3]));
    const auto dpr = static_cast<float>(devicePixelRatioF());
    const auto scale = std::max(dpr, .5f) * ui_scale;
    const auto dist = std::max(std::fabs(View.ZT), 1E-3f);
    const auto radius = std::max(m_scene_radius, 1E-3f);
    const auto fog_near = static_cast<float>(std::max(0.f, dist - radius * .9f));
    const auto fog_far = static_cast<float>(std::max(fog_near + .1f, dist + radius * 1.1f));
    const QVector3D fog_color(static_cast<float>(Color.BG.redF()), static_cast<float>(Color.BG.greenF()), static_cast<float>(Color.BG.blueF()));
    const QVector2D fog_range(fog_near, fog_far);
    const QVector2D viewport_size(viewport_w, viewport_h);

    const auto shadows_ready = m_shadow_fbo && m_shadow_program && m_shadow_program->isLinked() && m_fill_program && m_fill_program->isLinked();
    QMatrix4x4 light_mvp;
    QMatrix4x4 shadow_matrix;
    if(shadows_ready) {
        const auto center = .5f * (m_scene_min + m_scene_max);
        const auto light_distance = 2.5f * radius + 1.f;
        const auto light_eye = center + light_direction * light_distance;
        const auto light_up = std::fabs(light_direction.z()) > .95f ? QVector3D(0.f, 1.f, 0.f) : QVector3D(0.f, 0.f, 1.f);
        QMatrix4x4 light_view;
        light_view.setToIdentity();
        light_view.lookAt(light_eye, center, light_up);
        QMatrix4x4 light_proj;
        light_proj.setToIdentity();
        const auto half_extent = 1.25f * radius + .25f;
        const auto near_plane = std::max(.01f, light_distance - 1.25f * radius);
        const auto far_plane = std::max(near_plane + .1f, light_distance + 1.25f * radius);
        light_proj.ortho(-half_extent, half_extent, -half_extent, half_extent, near_plane, far_plane);
        light_mvp = light_proj * light_view;
        shadow_matrix.setToIdentity();
        shadow_matrix.translate(.5f, .5f, .5f);
        shadow_matrix.scale(.5f, .5f, .5f);
        shadow_matrix *= light_mvp;
    }

    if(shadows_ready) {
        const auto widget_fbo = defaultFramebufferObject();
        m_shadow_program->bind();
        m_shadow_program->setUniformValue(m_shadow_mvp, light_mvp);
        m_shadow_fbo->bind();
        glViewport(0, 0, shadow_map_size, shadow_map_size);
        glDisable(GL_BLEND);
        glEnable(GL_DEPTH_TEST);
        glDepthFunc(GL_LEQUAL);
        glDepthMask(GL_TRUE);
        glDisable(GL_CULL_FACE);
        glDisable(GL_DITHER);
        glClearColor(1.f, 1.f, 1.f, 1.f);
        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

        const auto draw_shadow_mesh = [&](MeshBuffer& buffer) {
            if(buffer.count <= 0) return;

            buffer.vertices.bind();
            glEnableVertexAttribArray(0);
            glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 9 * sizeof(GLfloat), reinterpret_cast<void*>(0));
            glDrawArrays(GL_TRIANGLES, 0, buffer.count);
            glDisableVertexAttribArray(0);
            buffer.vertices.release();
        };

        if(Switch.WALL) draw_shadow_mesh(m_wall_mesh);
        if(Switch.BRACE) draw_shadow_mesh(m_brace_mesh);
        if(Switch.FRAME) draw_shadow_mesh(m_beam_mesh);

        m_shadow_program->release();
        glEnable(GL_DITHER);
        glBindFramebuffer(GL_FRAMEBUFFER, widget_fbo);
        glViewport(viewport[0], viewport[1], viewport[2], viewport[3]);
    }

    glClearColor(Color.BG.redF(), Color.BG.greenF(), Color.BG.blueF(), 1.f);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

    glEnable(GL_DEPTH_TEST);
    glDepthFunc(GL_LEQUAL);
    glDepthMask(GL_TRUE);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    glDisable(GL_CULL_FACE);
#ifdef GL_POINT_SPRITE
    glEnable(GL_POINT_SPRITE);
#endif

    const auto draw_tube_buffer = [&](TubeBuffer& buffer, const float width_px, const bool shaded) {
        if(buffer.count <= 0) return;

        m_tube_program->setUniformValue(m_tube_width, width_px);
        m_tube_program->setUniformValue(m_tube_shaded, shaded ? 1.f : 0.f);

        buffer.vertices.bind();
        buffer.indices.bind();

        glEnableVertexAttribArray(0);
        glEnableVertexAttribArray(1);
        glEnableVertexAttribArray(2);
        glEnableVertexAttribArray(3);
        glEnableVertexAttribArray(4);
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 11 * sizeof(GLfloat), reinterpret_cast<void*>(0));
        glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 11 * sizeof(GLfloat), reinterpret_cast<void*>(3 * sizeof(GLfloat)));
        glVertexAttribPointer(2, 3, GL_FLOAT, GL_FALSE, 11 * sizeof(GLfloat), reinterpret_cast<void*>(6 * sizeof(GLfloat)));
        glVertexAttribPointer(3, 1, GL_FLOAT, GL_FALSE, 11 * sizeof(GLfloat), reinterpret_cast<void*>(9 * sizeof(GLfloat)));
        glVertexAttribPointer(4, 1, GL_FLOAT, GL_FALSE, 11 * sizeof(GLfloat), reinterpret_cast<void*>(10 * sizeof(GLfloat)));

        glDrawElements(GL_TRIANGLES, buffer.count, GL_UNSIGNED_INT, nullptr);

        glDisableVertexAttribArray(0);
        glDisableVertexAttribArray(1);
        glDisableVertexAttribArray(2);
        glDisableVertexAttribArray(3);
        glDisableVertexAttribArray(4);

        buffer.indices.release();
        buffer.vertices.release();
    };

    const auto bind_fill_program = [&]() {
        if(shadows_ready) {
            glActiveTexture(GL_TEXTURE0);
            glBindTexture(GL_TEXTURE_2D, m_shadow_fbo->texture());
        }

        m_fill_program->bind();
        m_fill_program->setUniformValue(m_fill_mvp, current_trans);
        m_fill_program->setUniformValue(m_fill_fog_range, fog_range);
        m_fill_program->setUniformValue(m_fill_fog_color, fog_color);
        m_fill_program->setUniformValue(m_fill_camera_pos, camera_world);
        m_fill_program->setUniformValue(m_fill_light_dir, light_direction);
        m_fill_program->setUniformValue(m_fill_shadow_matrix, shadow_matrix);
        m_fill_program->setUniformValue(m_fill_shadow_map, 0);
        const auto texel = 1.f / static_cast<float>(shadow_map_size);
        m_fill_program->setUniformValue(m_fill_shadow_texel, QVector2D(texel, texel));
        m_fill_program->setUniformValue(m_fill_shadows_enabled, shadows_ready ? 1.f : 0.f);
    };

    const auto draw_surface = [&](MeshBuffer& buffer, const float alpha, const float specular, const float normal_offset, const float mode) {
        if(buffer.count <= 0) return;

        m_fill_program->setUniformValue(m_fill_alpha, alpha);
        m_fill_program->setUniformValue(m_fill_specular, specular);
        m_fill_program->setUniformValue(m_fill_shadow_normal_offset, normal_offset);
        m_fill_program->setUniformValue(m_fill_mode, mode);

        buffer.vertices.bind();
        glEnableVertexAttribArray(0);
        glEnableVertexAttribArray(1);
        glEnableVertexAttribArray(2);
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 9 * sizeof(GLfloat), reinterpret_cast<void*>(0));
        glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 9 * sizeof(GLfloat), reinterpret_cast<void*>(3 * sizeof(GLfloat)));
        glVertexAttribPointer(2, 3, GL_FLOAT, GL_FALSE, 9 * sizeof(GLfloat), reinterpret_cast<void*>(6 * sizeof(GLfloat)));
        glDrawArrays(GL_TRIANGLES, 0, buffer.count);
        glDisableVertexAttribArray(0);
        glDisableVertexAttribArray(1);
        glDisableVertexAttribArray(2);
        buffer.vertices.release();
    };

    // Grid and axes form the background.
    m_tube_program->bind();
    m_tube_program->setUniformValue(m_tube_mvp, current_trans);
    m_tube_program->setUniformValue(m_tube_viewport, viewport_size);
    m_tube_program->setUniformValue(m_tube_fog_range, fog_range);
    m_tube_program->setUniformValue(m_tube_fog_color, fog_color);

    if(Switch.GRID && Size.GRID_NUM > 0 && Size.GRID > 0.f)
        draw_tube_buffer(m_grid_tubes, std::max(1.f, scale), false);
    if(Switch.AXIS)
        draw_tube_buffer(m_axis_tubes, std::max(1.5f, 2.f * scale), true);

    // Projected shadows are blended onto the ground plane before the walls.
    if(shadows_ready && m_ground_mesh.count > 0 && camera_world.z() > 0.f) {
        bind_fill_program();
        glDepthMask(GL_FALSE);
        draw_surface(m_ground_mesh, .24f, 0.f, 0.f, 1.f);
        glDepthMask(GL_TRUE);
    }

    // 1. Walls
    if(m_wall_mesh.count > 0) {
        bind_fill_program();
        glDepthMask(GL_FALSE);
        draw_surface(m_wall_mesh, .26f, .32f, 0.f, 0.f);
        glDepthMask(GL_TRUE);
    }

    const auto line_width = std::max(Size.LINE_WIDTH, 1.f) * scale;
    const auto bar_normal_offset = std::max(radius * .0015f, 1E-4f);

    // 2. Braces
    m_tube_program->bind();
    draw_tube_buffer(m_brace_tubes, line_width, true);
    if(m_brace_mesh.count > 0) {
        bind_fill_program();
        draw_surface(m_brace_mesh, 1.f, .62f, bar_normal_offset, 0.f);
    }

    // 3. Beams
    m_tube_program->bind();
    draw_tube_buffer(m_beam_tubes, line_width, true);
    if(m_beam_mesh.count > 0) {
        bind_fill_program();
        draw_surface(m_beam_mesh, 1.f, .62f, bar_normal_offset, 0.f);
    }

    // 4. Masses, then 5. nodes so the node marker sits on top. Point sprites
    // write their spherical surface depth in the fragment shader, so they
    // occlude and are occluded by solid geometry like real spheres.
    m_point_program->bind();
    m_point_program->setUniformValue(m_point_mvp, current_trans);
    m_point_program->setUniformValue(m_point_fog_range, fog_range);
    m_point_program->setUniformValue(m_point_fog_color, fog_color);

    const auto aspect = height() > 0 ? static_cast<float>(width()) / static_cast<float>(height()) : 1.f;
    QMatrix4x4 projection;
    projection.perspective(View.FOV, aspect, View.NEAR_PLANE, View.FAR_PLANE);
    const auto proj_y = std::max(projection(1, 1), 1E-4f);
    m_point_program->setUniformValue(m_point_proj_z_scale, projection(2, 2));
    m_point_program->setUniformValue(m_point_proj_z_bias, projection(2, 3));

    const auto draw_points = [&](MeshBuffer& buffer, const float point_size) {
        if(buffer.count <= 0) return;

        m_point_program->setUniformValue(m_point_radius, point_size / std::max(1.f, viewport_h * proj_y));

        buffer.vertices.bind();
        glEnableVertexAttribArray(0);
        glEnableVertexAttribArray(1);
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), reinterpret_cast<void*>(0));
        glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), reinterpret_cast<void*>(3 * sizeof(GLfloat)));
        glPointSize(point_size);
        glDrawArrays(GL_POINTS, 0, buffer.count);
        glDisableVertexAttribArray(0);
        glDisableVertexAttribArray(1);
        buffer.vertices.release();
    };

    // Masses participate in depth testing but do not write depth, so they
    // cannot hide the node marker drawn at the same position.
    glDepthMask(GL_FALSE);
    draw_points(m_mass_points, std::max(1.f, std::max(Size.MASS, 0.f) * scale));
    glDepthMask(GL_TRUE);
    draw_points(m_node_points, std::max(1.f, std::max(Size.PT, 0.f) * scale));

    // BCs and loads remain annotation overlays so they are not clipped.
    glDisable(GL_DEPTH_TEST);

    // 6. Boundary conditions
    if(Switch.BC) {
        if(m_bc_fill_mesh.count > 0) {
            bind_fill_program();
            glDepthMask(GL_FALSE);
            draw_surface(m_bc_fill_mesh, .58f, .12f, 0.f, 0.f);
            glDepthMask(GL_TRUE);
        }

        m_tube_program->bind();
        draw_tube_buffer(m_bc_tubes, line_width, true);
    }

    // 7. Loads
    if(Switch.LOAD) {
        m_tube_program->bind();
        draw_tube_buffer(m_load_tubes, line_width, true);
    }

    glEnable(GL_DEPTH_TEST);

    m_point_program->release();
    m_fill_program->release();
    m_tube_program->release();

    glDisable(GL_DEPTH_TEST);
    glDisable(GL_BLEND);

    if(Switch.AXIS || Switch.NODE_LABEL || Switch.ELEMENT_LABEL) paintLabels();
}

void ModelRenderer::paintLabels() {
    QPainter painter(this);
    painter.setRenderHint(QPainter::Antialiasing, true);
    painter.setRenderHint(QPainter::TextAntialiasing, true);

    QFont font = painter.font();
    font.setPointSizeF(9.5 * ui_scale);
    font.setWeight(QFont::DemiBold);
    painter.setFont(font);

    const QFontMetricsF metrics(font);
    const auto light_bg = Color.BG.lightness() > 127;
    const QColor halo_color = Color.BG;
    const QColor text_color = light_bg ? QColor(15, 23, 42) : QColor(241, 245, 249);

    const auto width_px = width();
    const auto height_px = height();

    // For large models, keep at most one label per screen cell to preserve legibility and speed.
    const bool limit_density = (m_node_labels.size() + m_element_labels.size()) > 250;
    const int cell_w = std::max(1, qRound(64 * ui_scale));
    const int cell_h = std::max(1, qRound(22 * ui_scale));
    const auto cols = std::max(1, width_px / cell_w + 1);
    const auto rows = std::max(1, height_px / cell_h + 1);
    std::vector<unsigned char> occupied;
    if(limit_density) occupied.assign(static_cast<std::size_t>(cols) * rows, 0);

    const auto draw_label = [&](const QVector3D& position, const QString& text, const QColor& color, const QPointF& offset) {
        QPointF screen_pos;
        if(!projectToScreen(position, screen_pos)) return;

        screen_pos += offset;

        const auto margin = 64.f * ui_scale;
        if(screen_pos.x() < -margin || screen_pos.x() > static_cast<float>(width_px) + margin || screen_pos.y() < -margin || screen_pos.y() > static_cast<float>(height_px) + margin) return;

        if(limit_density) {
            const auto cx = std::clamp(static_cast<int>(screen_pos.x()) / cell_w, 0, cols - 1);
            const auto cy = std::clamp(static_cast<int>(screen_pos.y()) / cell_h, 0, rows - 1);
            const auto idx = static_cast<std::size_t>(cy) * cols + cx;
            if(occupied.at(idx)) return;
            occupied[idx] = 1;
        }

        const auto advance = metrics.horizontalAdvance(text);
        const auto x = screen_pos.x() - advance * .5;
        const auto y = screen_pos.y() + (metrics.ascent() - metrics.descent()) * .5;
        const qreal halo_offset = 1.15 * ui_scale;

        painter.setPen(halo_color);
        painter.drawText(QPointF(x - halo_offset, y - halo_offset), text);
        painter.drawText(QPointF(x + halo_offset, y - halo_offset), text);
        painter.drawText(QPointF(x - halo_offset, y + halo_offset), text);
        painter.drawText(QPointF(x + halo_offset, y + halo_offset), text);
        painter.setPen(color);
        painter.drawText(QPointF(x, y), text);
    };

    const auto shift = QVector3D{Size.XSHIFT, Size.YSHIFT, Size.ZSHIFT};

    if(Switch.NODE_LABEL)
        for(const auto& label : m_node_labels) draw_label(label.position + shift, label.text, text_color, QPointF(7.0 * ui_scale, -7.0 * ui_scale));

    if(Switch.ELEMENT_LABEL)
        for(const auto& label : m_element_labels) draw_label(label.position + shift, label.text, text_color, QPointF{});

    if(Switch.AXIS) {
        const auto axis = std::max(Size.AXIS, 1.f);
        const auto x_color = light_bg ? QColor(185, 28, 28) : QColor(248, 113, 113);
        const auto y_color = light_bg ? QColor(21, 128, 61) : QColor(74, 222, 128);
        const auto z_color = light_bg ? QColor(29, 78, 216) : QColor(96, 165, 250);

        draw_label(QVector3D{axis * 1.04f, 0.f, 0.f}, QStringLiteral("X"), x_color, QPointF{});
        draw_label(QVector3D{0.f, axis * 1.04f, 0.f}, QStringLiteral("Y"), y_color, QPointF{});
        draw_label(QVector3D{0.f, 0.f, axis * 1.04f}, QStringLiteral("Z"), z_color, QPointF{});
    }

    painter.end();
}

ModelRenderer::PickedObject ModelRenderer::pickObject(const QPoint& pos) const {
    if(!model_ptr) return {};

    const auto click = QPointF(pos);
    const auto dpr = std::max(static_cast<float>(devicePixelRatioF()), .5f);

    const auto& node_pool = model_ptr->getNodePool();
    const auto node_radius = std::max(9.f, std::max(1.f, Size.PT * dpr) * .75f) * ui_scale;
    auto best_node_dist2 = node_radius * node_radius;
    auto best_node_depth = std::numeric_limits<float>::max();
    auto best_node_tag = 0;

    for(const auto& [tag, node] : node_pool) {
        QPointF screen_pos;
        if(!projectToScreen(node.position, screen_pos)) continue;

        const auto dx = static_cast<float>(screen_pos.x() - click.x());
        const auto dy = static_cast<float>(screen_pos.y() - click.y());
        const auto dist2 = dx * dx + dy * dy;
        if(dist2 > best_node_dist2) continue;

        const auto depth = (current_trans * QVector4D(node.position, 1.f)).w();
        if(dist2 < best_node_dist2 - .01f || (std::fabs(dist2 - best_node_dist2) <= .01f && depth < best_node_depth)) {
            best_node_dist2 = dist2;
            best_node_depth = depth;
            best_node_tag = tag;
        }
    }

    if(best_node_tag != 0) return {ObjectType::Node, best_node_tag};

    const auto& element_pool = model_ptr->getElementPool();
    const auto line_radius = std::max(6.f, std::max(Size.LINE_WIDTH, 1.f) + 4.f) * ui_scale;
    auto best_element_dist2 = std::numeric_limits<float>::max();
    auto best_element_depth = std::numeric_limits<float>::max();
    auto best_element_tag = 0;

    for(const auto& [tag, element] : element_pool) {
        if(element.type == Database::Element::Type::Wall && !Switch.WALL) continue;
        if(element.type == Database::Element::Type::Frame && !Switch.FRAME) continue;
        if(element.type == Database::Element::Type::Brace && !Switch.BRACE) continue;
        if(element.encoding.size() < 2) continue;

        const auto it_a = node_pool.find(element.encoding.at(0));
        const auto it_b = node_pool.find(element.encoding.at(1));
        if(it_a == node_pool.end() || it_b == node_pool.end()) continue;

        const auto& a = it_a->second.position;
        const auto& b = it_b->second.position;
        auto dist2 = 0.f;
        auto pick_radius = line_radius;
        auto depth = 0.f;

        if(element.type == Database::Element::Type::Wall) {
            QVector3D p0;
            QVector3D p1;
            QVector3D p2;
            QVector3D p3;

            if(element.orient == 1) {
                const auto y = a.y();
                p0 = QVector3D(a.x(), y, a.z());
                p1 = QVector3D(b.x(), y, a.z());
                p2 = QVector3D(b.x(), y, b.z());
                p3 = QVector3D(a.x(), y, b.z());
            }
            else {
                const auto x = a.x();
                p0 = QVector3D(x, a.y(), a.z());
                p1 = QVector3D(x, b.y(), a.z());
                p2 = QVector3D(x, b.y(), b.z());
                p3 = QVector3D(x, a.y(), b.z());
            }

            const std::array<QVector3D, 4> corners = {p0, p1, p2, p3};
            std::array<QPointF, 4> quad;
            auto valid = true;
            for(auto i = 0; i < 4; ++i)
                if(!projectToScreen(corners.at(i), quad.at(i))) {
                    valid = false;
                    break;
                }
            if(!valid) continue;

            depth = .25f * ((current_trans * QVector4D(p0, 1.f)).w() + (current_trans * QVector4D(p1, 1.f)).w() +
                            (current_trans * QVector4D(p2, 1.f)).w() + (current_trans * QVector4D(p3, 1.f)).w());

            if(pointInQuad(click, quad)) {
                dist2 = 0.f;
            }
            else {
                dist2 = std::numeric_limits<float>::max();
                for(auto i = 0; i < 4; ++i) dist2 = std::min(dist2, pointSegmentDistanceSquared(click, quad.at(i), quad.at((i + 1) % 4)));
            }
        }
        else {
            QPointF screen_a;
            QPointF screen_b;
            if(!projectToScreen(a, screen_a) || !projectToScreen(b, screen_b)) continue;
            auto segment_t = 0.f;
            dist2 = pointSegmentDistanceSquared(click, screen_a, screen_b, &segment_t);

            float section_width = 0.f;
            float section_height = 0.f;
            QVector3D axis;
            QVector3D side;
            QVector3D vertical;
            const auto midway = .5f * (a + b);
            QPointF midway_screen;
            if(getFrameSectionSize(model_ptr, element.section_tag, section_width, section_height) && computeBeamFrame(a, b, axis, side, vertical) && projectToScreen(midway, midway_screen)) {
                const auto half_width = .5f * section_width;
                const auto half_height = .5f * section_height;
                const std::array<QVector3D, 4> offsets = {
                    -side * half_width - vertical * half_height,
                    side * half_width - vertical * half_height,
                    side * half_width + vertical * half_height,
                    -side * half_width + vertical * half_height,
                };
                auto screen_radius = 0.f;
                for(const auto& offset : offsets) {
                    QPointF corner_screen;
                    if(!projectToScreen(midway + offset, corner_screen)) continue;
                    const auto dx = static_cast<float>(corner_screen.x() - midway_screen.x());
                    const auto dy = static_cast<float>(corner_screen.y() - midway_screen.y());
                    screen_radius = std::max(screen_radius, std::sqrt(dx * dx + dy * dy));
                }
                pick_radius = std::max(pick_radius, screen_radius);
            }

            depth = (current_trans * QVector4D(a + segment_t * (b - a), 1.f)).w();
        }

        if(dist2 > pick_radius * pick_radius) continue;

        // Prefer the frontmost element when several overlap on screen.
        if(depth < best_element_depth - 1E-4f || (std::fabs(depth - best_element_depth) <= 1E-4f && dist2 < best_element_dist2)) {
            best_element_dist2 = dist2;
            best_element_depth = depth;
            best_element_tag = tag;
        }
    }

    if(best_element_tag != 0) return {ObjectType::Element, best_element_tag};
    return {};
}

QString ModelRenderer::describeNode(const int tag) const {
    if(!model_ptr) return {};

    const auto it = model_ptr->getNodePool().find(tag);
    if(it == model_ptr->getNodePool().end()) return {};

    const auto& node = it->second;
    auto text = tr("Node %1").arg(tag);
    text += tr("\nPosition: (%1, %2, %3)")
                .arg(node.position.x(), 0, 'g', 6)
                .arg(node.position.y(), 0, 'g', 6)
                .arg(node.position.z(), 0, 'g', 6);

    const char* dof_names[] = {"X", "Y", "Z", "RX", "RY", "RZ"};
    QStringList fixed;
    for(auto i = 0; i < 6 && i < node.fixity.size(); ++i)
        if(node.fixity.at(i)) fixed << dof_names[i];
    text += tr("\nBoundary condition: %1").arg(fixed.isEmpty() ? tr("Free") : fixed.join(' '));

    if(node.mass > 0.) text += tr("\nMass: %1").arg(node.mass, 0, 'g', 6);

    const char* load_names[] = {"FX", "FY", "FZ", "MX", "MY", "MZ"};
    QStringList loads;
    for(auto i = 0; i < 6 && i < node.load.size(); ++i)
        if(std::fabs(node.load.at(i)) > 0.) loads << QStringLiteral("%1=%2").arg(load_names[i]).arg(node.load.at(i), 0, 'g', 6);
    if(!loads.isEmpty()) text += tr("\nLoad: %1").arg(loads.join(", "));

    return text;
}

QString ModelRenderer::describeElement(const int tag) const {
    if(!model_ptr) return {};

    const auto& element_pool = model_ptr->getElementPool();
    const auto it = element_pool.find(tag);
    if(it == element_pool.end()) return {};

    const auto& element = it->second;
    auto type_name = tr("Frame");
    if(element.type == Database::Element::Type::Wall) type_name = tr("Wall");
    else if(element.type == Database::Element::Type::Brace) type_name = tr("Brace");

    auto text = tr("Element %1 (%2)").arg(tag).arg(type_name);

    QStringList node_tags;
    for(const auto node_tag : element.encoding) node_tags << QString::number(node_tag);
    if(!node_tags.isEmpty()) text += tr("\nNodes: %1").arg(node_tags.join(", "));

    text += tr("\nSection: %1").arg(element.section_tag);

    if(element.type == Database::Element::Type::Wall) {
        text += tr("\nOrientation: %1").arg(element.orient == 1 ? tr("X") : tr("Y"));

        const auto& wall_pool = model_ptr->getWallSectionPool();
        const auto it_section = wall_pool.find(element.section_tag);
        if(it_section != wall_pool.end() && it_section->second.parameter.size() >= 6) {
            const auto& p = it_section->second.parameter;
            text += tr("\nWall parameters: %1, %2, %3, %4, %5, %6")
                        .arg(p.at(0), 0, 'g', 6)
                        .arg(p.at(1), 0, 'g', 6)
                        .arg(p.at(2), 0, 'g', 6)
                        .arg(p.at(3), 0, 'g', 6)
                        .arg(p.at(4), 0, 'g', 6)
                        .arg(p.at(5), 0, 'g', 6);
        }
    }
    else {
        const auto& frame_pool = model_ptr->getFrameSectionPool();
        const auto it_section = frame_pool.find(element.section_tag);
        if(it_section != frame_pool.end() && it_section->second.parameter.size() >= 4) {
            const auto& section = it_section->second;
            const auto& p = section.parameter;
            text += tr("\nMaterial: %1").arg(section.type == Database::FrameSection::Type::Wood ? tr("Wood") : tr("Steel"));
            text += tr("\nE = %1, G = %2, W = %3, H = %4")
                        .arg(p.at(0), 0, 'g', 6)
                        .arg(p.at(1), 0, 'g', 6)
                        .arg(p.at(2), 0, 'g', 6)
                        .arg(p.at(3), 0, 'g', 6);
        }
    }

    return text;
}

void ModelRenderer::showContextMenu(const QPoint& pos, const PickedObject& picked) {
    if(!model_ptr || picked.type == ObjectType::None) return;

    const auto is_node = picked.type == ObjectType::Node;
    const auto description = is_node ? describeNode(picked.tag) : describeElement(picked.tag);
    if(description.isEmpty()) return;

    QMenu menu(this);
    auto* info_label = new QLabel(description);
    info_label->setTextFormat(Qt::PlainText);
    info_label->setContentsMargins(8, 6, 8, 6);
    auto* info_action = new QWidgetAction(&menu);
    info_action->setDefaultWidget(info_label);
    menu.addAction(info_action);
    menu.addSeparator();
    QAction* delete_action = menu.addAction(is_node ? tr("Delete Node %1").arg(picked.tag) : tr("Delete Element %1").arg(picked.tag));

    if(menu.exec(mapToGlobal(pos)) != delete_action) return;

    // Make sure the object still exists before recording an undo snapshot.
    const auto exists = is_node ? model_ptr->getNodePool().count(picked.tag) != 0 : model_ptr->getElementPool().count(picked.tag) != 0;
    if(!exists) return;

    emit modelAboutToDelete();
    const auto removed = is_node ? model_ptr->removeNode(picked.tag) : model_ptr->removeElement(picked.tag);
    if(!removed) return;

    update();
    emit modelChanged();
}

void ModelRenderer::mousePressEvent(QMouseEvent* event) {
    m_last_pos = event->pos();
    if(event->button() == Qt::LeftButton) {
        m_left_press_pos = event->pos();
        m_left_drag = false;
    }
    else if(event->button() == Qt::RightButton) {
        m_right_press_pos = event->pos();
        m_right_drag = false;
    }
}

void ModelRenderer::mouseReleaseEvent(QMouseEvent* event) {
    if(event->button() == Qt::LeftButton) {
        const auto moved = (event->pos() - m_left_press_pos).manhattanLength();
        if(!m_left_drag && moved <= QApplication::startDragDistance()) {
            const auto picked = pickObject(event->pos());
            if(picked.type == ObjectType::Node)
                emit nodeClicked(picked.tag);
            else if(picked.type == ObjectType::Element)
                emit elementClicked(picked.tag);
            else
                emit selectionCleared();
        }
        m_left_drag = false;
        return;
    }

    if(event->button() != Qt::RightButton) return;

    const auto moved = (event->pos() - m_right_press_pos).manhattanLength();
    if(!m_right_drag && moved <= QApplication::startDragDistance()) {
        const auto picked = pickObject(event->pos());
        if(picked.type != ObjectType::None) showContextMenu(event->pos(), picked);
    }
    m_right_drag = false;
}

void ModelRenderer::contextMenuEvent(QContextMenuEvent* event) {
    // Right-click menus are handled on mouse release so that right-dragging can still rotate the view.
    event->accept();
}

void ModelRenderer::mouseMoveEvent(QMouseEvent* event) {
    const auto dx = static_cast<float>(event->pos().x() - m_last_pos.x());
    const auto dy = static_cast<float>(event->pos().y() - m_last_pos.y());

    if(event->buttons() & Qt::LeftButton) {
        if((event->pos() - m_left_press_pos).manhattanLength() > QApplication::startDragDistance()) m_left_drag = true;
        setViewXR(View.XR + .5f * dy);
        setViewYR(View.YR + .5f * dx);
    }
    else if(event->buttons() & Qt::RightButton) {
        if((event->pos() - m_right_press_pos).manhattanLength() > QApplication::startDragDistance()) m_right_drag = true;
        setViewXR(View.XR + .5f * dy);
        setViewZR(View.ZR + .5f * dx);
    }
    else if(event->buttons() & Qt::MiddleButton) {
        setViewXT(View.XT + .002f * dx * View.ZT);
        setViewYT(View.YT + .002f * dy * View.ZT);
    }

    m_last_pos = event->pos();

    update();
}

void ModelRenderer::wheelEvent(QWheelEvent* event) {
    setViewZT(View.ZT + View.ZT * static_cast<float>(event->angleDelta().y()) * .002f);

    update();
}

void ModelRenderer::setPlane() {
    const auto dist = std::max(std::fabs(View.ZT), 1E-3f);
    const auto radius = m_scene_radius;

    View.NEAR_PLANE = std::max(.1f, (dist > radius ? .5f * (dist - radius) : dist * .01f));
    View.FAR_PLANE = std::max(View.NEAR_PLANE + 1.f, 1.5f * (dist + radius));
}
