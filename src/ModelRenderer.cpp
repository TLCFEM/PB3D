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
#include <QMouseEvent>
#include <QPainterPath>
#include <cmath>
#include <limits>

bool ModelRenderer::projectToScreen(const QVector3D& position, QPointF& screen_pos) const {
    const auto clip_pos = current_trans * QVector4D(position.x(), position.y(), position.z(), 1.);

    if(clip_pos.w() <= 1E-6f) return false;

    const auto norm_x = clip_pos.x() / clip_pos.w();
    const auto norm_y = clip_pos.y() / clip_pos.w();
    const auto norm_z = clip_pos.z() / clip_pos.w();

    if(norm_z > 1.f || norm_z < -1.f) return false;

    screen_pos = QPointF((.5f + .5f * norm_x) * width(), (.5f - .5f * norm_y) * height());

    return true;
}

const char* ModelRenderer::vertexSource =
    "#version 120\n"
    "attribute vec3 position;\n"
    "attribute vec3 i_color;\n"
    "varying vec3 m_color;\n"
    "uniform mat4 trans_mat;\n"
    "void main(){\n"
    "    gl_Position = trans_mat * vec4(position, 1.0);\n"
    "    m_color = i_color;\n"
    "}\n";

const char* ModelRenderer::fragmentSource =
    "#version 120\n"
    "varying vec3 m_color;\n"
    "uniform int round_point;\n"
    "void main(){\n"
    "    if(round_point == 1){\n"
    "        vec2 p = gl_PointCoord * 2.0 - 1.0;\n"
    "        float d = length(p);\n"
    "        if(d > 1.0) discard;\n"
    "        gl_FragColor = vec4(m_color, 1.0 - smoothstep(0.82, 1.0, d));\n"
    "    } else {\n"
    "        gl_FragColor = vec4(m_color, 1.0);\n"
    "    }\n"
    "}\n";

void ModelRenderer::setModel(Database* ptr) { model_ptr = ptr; }

void ModelRenderer::resetView() {
    View = PlotView();

    if(!model_ptr || model_ptr->getNodePool().empty()) {
        repaint();
        return;
    }

    const auto& node_pool = model_ptr->getNodePool();

    if(!node_pool.empty()) {
        QVector3D min_pos(std::numeric_limits<float>::max(), std::numeric_limits<float>::max(), std::numeric_limits<float>::max());
        QVector3D max_pos(std::numeric_limits<float>::lowest(), std::numeric_limits<float>::lowest(), std::numeric_limits<float>::lowest());

        for(const auto& [fst, snd] : node_pool) {
            min_pos.setX(std::min(min_pos.x(), snd.position.x()));
            min_pos.setY(std::min(min_pos.y(), snd.position.y()));
            min_pos.setZ(std::min(min_pos.z(), snd.position.z()));
            max_pos.setX(std::max(max_pos.x(), snd.position.x()));
            max_pos.setY(std::max(max_pos.y(), snd.position.y()));
            max_pos.setZ(std::max(max_pos.z(), snd.position.z()));
        }

        const auto center = .5f * (min_pos + max_pos);
        const auto radius = std::max(.5f * (max_pos - min_pos).length(), 1E-3f);

        const auto vfov = std::max(static_cast<float>(View.FOV), 1.f) * 3.14159265358979323846f / 180.f;
        const auto aspect = height() > 0 ? static_cast<float>(width()) / static_cast<float>(height()) : 1.f;
        const auto hfov = 2.f * std::atan(std::tan(vfov * .5f) * aspect);
        const auto dist = 1.15f * std::max(radius / std::tan(vfov * .5f), radius / std::tan(hfov * .5f));

        View.XT = center.x();
        View.YT = center.y();
        View.ZC = center.z();
        View.ZT = -dist;
    }

    repaint();
}

void ModelRenderer::initializeGL() {
    initializeOpenGLFunctions();
    glEnable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    glEnable(GL_LINE_SMOOTH);
    glHint(GL_LINE_SMOOTH_HINT, GL_NICEST);
#ifdef GL_POINT_SPRITE
    glEnable(GL_POINT_SPRITE);
#endif

    m_program = std::make_unique<QOpenGLShaderProgram>();
    m_program->addShaderFromSourceCode(QOpenGLShader::Vertex, vertexSource);
    m_program->addShaderFromSourceCode(QOpenGLShader::Fragment, fragmentSource);
    m_program->bindAttributeLocation("position", 0);
    m_program->bindAttributeLocation("i_color", 1);
    m_program->link();
    m_program->bind();

    m_trans_mat = m_program->uniformLocation("trans_mat");
    m_round_point = m_program->uniformLocation("round_point");

    m_program->release();

    m_buffer.create();
}

void ModelRenderer::paintGL() {
    glClearColor(Color.BG.redF(), Color.BG.greenF(), Color.BG.blueF(), 1);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

    glEnable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    glEnable(GL_LINE_SMOOTH);

    setPlane();

    m_program->bind();
    m_program->setUniformValue(m_trans_mat, current_trans = getTransformation());
    m_program->setUniformValue(m_round_point, 0);

    glLineWidth(1);
    glEnableVertexAttribArray(0);
    glEnableVertexAttribArray(1);

    if(Switch.AXIS) paintAxis();

    glLineWidth(Size.LINE_WIDTH);

    paintElement();
    if(Switch.BC) paintBC();
    if(Switch.LOAD) paintLoad();

    glPointSize(Size.PT);
    m_program->setUniformValue(m_round_point, 1);
    paintNode();
    paintMass();

    m_program->setUniformValue(m_round_point, 0);
    m_program->release();

    if(Switch.AXIS || Switch.NODE_LABEL || Switch.ELEMENT_LABEL) paintLabels();
}

void ModelRenderer::paintAxis() {
    const auto color = Color.GRID;

    if(Switch.GRID && Size.GRID_NUM > 0 && Size.GRID > 0.f) {
        const auto limit = Size.GRID_NUM / 2;
        const auto bound = static_cast<float>(limit) * Size.GRID;

        std::vector<GLfloat> grid_data;
        grid_data.reserve(static_cast<std::size_t>(2 * limit + 1) * 24ull);

        const auto append_grid_point = [&](const float x, const float y) {
            grid_data.emplace_back(x);
            grid_data.emplace_back(y);
            grid_data.emplace_back(0.f);
            grid_data.emplace_back(color.redF());
            grid_data.emplace_back(color.greenF());
            grid_data.emplace_back(color.blueF());
        };

        for(auto I = -limit; I <= limit; ++I) {
            const auto edge = static_cast<float>(I) * Size.GRID;
            append_grid_point(edge, -bound);
            append_grid_point(edge, bound);
            append_grid_point(-bound, edge);
            append_grid_point(bound, edge);
        }

        m_buffer.bind();
        m_buffer.allocate(grid_data.data(), sizeof(GLfloat) * static_cast<int>(grid_data.size()));
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), nullptr);
        glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), reinterpret_cast<void*>(3 * sizeof(GLfloat)));
        glLineWidth(1);
        glDrawArrays(GL_LINES, 0, static_cast<GLsizei>(grid_data.size() / 6));
        m_buffer.release();
    }

    const auto axis = std::max(Size.AXIS, 1.f);

    std::vector<GLfloat> axis_data;
    axis_data.reserve(36);

    const auto append_axis_point = [&](const float x, const float y, const float z, const QColor& c) {
        axis_data.emplace_back(x);
        axis_data.emplace_back(y);
        axis_data.emplace_back(z);
        axis_data.emplace_back(c.redF());
        axis_data.emplace_back(c.greenF());
        axis_data.emplace_back(c.blueF());
    };

    const QColor x_color(219, 68, 62);
    const QColor y_color(52, 168, 83);
    const QColor z_color(59, 130, 246);

    append_axis_point(-axis, 0.f, 0.f, x_color);
    append_axis_point(axis, 0.f, 0.f, x_color);
    append_axis_point(0.f, -axis, 0.f, y_color);
    append_axis_point(0.f, axis, 0.f, y_color);
    append_axis_point(0.f, 0.f, -axis, z_color);
    append_axis_point(0.f, 0.f, axis, z_color);

    m_buffer.bind();
    m_buffer.allocate(axis_data.data(), sizeof(GLfloat) * static_cast<int>(axis_data.size()));
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), nullptr);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), reinterpret_cast<void*>(3 * sizeof(GLfloat)));
    glLineWidth(1.5f);
    glDrawArrays(GL_LINES, 0, static_cast<GLsizei>(axis_data.size() / 6));
    m_buffer.release();
}

void ModelRenderer::paintNode() {
    std::vector<GLfloat> node_data;

    const auto& node_pool = model_ptr->getNodePool();

    node_data.reserve(6 * node_pool.size());

    for(auto& [fst, snd] : node_pool) {
        node_data.emplace_back(snd.position.x());
        node_data.emplace_back(snd.position.y());
        node_data.emplace_back(snd.position.z());
        if(snd.highlighted) {
            node_data.emplace_back(Color.HL.redF());
            node_data.emplace_back(Color.HL.greenF());
            node_data.emplace_back(Color.HL.blueF());
        }
        else {
            node_data.emplace_back(Color.NODE.redF());
            node_data.emplace_back(Color.NODE.greenF());
            node_data.emplace_back(Color.NODE.blueF());
        }
    }

    m_buffer.bind();

    m_buffer.allocate(node_data.data(), sizeof(GLfloat) * static_cast<int>(node_data.size()));

    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), nullptr);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), reinterpret_cast<void*>(3 * sizeof(GLfloat)));

    glDrawArrays(GL_POINTS, 0, static_cast<GLsizei>(node_pool.size()));

    m_buffer.release();
}

void ModelRenderer::paintElement() {
    std::vector<GLfloat> element_data;

    auto ele_color = [&](const Database::Element& snd) {
        if(snd.highlighted) {
            element_data.emplace_back(Color.HL.redF());
            element_data.emplace_back(Color.HL.greenF());
            element_data.emplace_back(Color.HL.blueF());
        }
        else if(snd.type == Database::Element::Type::Frame) {
            element_data.emplace_back(Color.FRAME.redF());
            element_data.emplace_back(Color.FRAME.greenF());
            element_data.emplace_back(Color.FRAME.blueF());
        }
        else if(snd.type == Database::Element::Type::Wall) {
            element_data.emplace_back(Color.WALL.redF());
            element_data.emplace_back(Color.WALL.greenF());
            element_data.emplace_back(Color.WALL.blueF());
        }
        else {
            element_data.emplace_back(Color.BRACE.redF());
            element_data.emplace_back(Color.BRACE.greenF());
            element_data.emplace_back(Color.BRACE.blueF());
        }
    };

    const auto& node_pool = model_ptr->getNodePool();
    const auto& element_pool = model_ptr->getElementPool();

    element_data.reserve(12 * element_pool.size());

    for(const auto& [fst, snd] : element_pool) {
        if(snd.type == Database::Element::Type::Wall && !Switch.WALL) continue;
        if(snd.type == Database::Element::Type::Frame && !Switch.FRAME) continue;
        if(snd.type == Database::Element::Type::Brace && !Switch.BRACE) continue;

        element_data.emplace_back(node_pool.at(snd.encoding.at(0)).position.x());
        element_data.emplace_back(node_pool.at(snd.encoding.at(0)).position.y());
        element_data.emplace_back(node_pool.at(snd.encoding.at(0)).position.z());
        ele_color(snd);
        element_data.emplace_back(node_pool.at(snd.encoding.at(1)).position.x());
        element_data.emplace_back(node_pool.at(snd.encoding.at(1)).position.y());
        element_data.emplace_back(node_pool.at(snd.encoding.at(1)).position.z());
        ele_color(snd);
    }

    m_buffer.bind();

    m_buffer.allocate(element_data.data(), sizeof(GLfloat) * static_cast<int>(element_data.size()));

    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), nullptr);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), reinterpret_cast<void*>(3 * sizeof(GLfloat)));

    glDrawArrays(GL_LINES, 0, static_cast<GLsizei>(element_data.size() / 6));

    m_buffer.release();
}

void ModelRenderer::paintLabels() {
    const auto& node_pool = model_ptr->getNodePool();
    const auto& element_pool = model_ptr->getElementPool();

    const auto light_bg = Color.BG.lightness() > 127;
    const QColor halo_color = Color.BG;
    const QColor text_color = light_bg ? QColor(15, 23, 42) : QColor(241, 245, 249);

    QFont font;
    font.setPointSizeF(9.5);
    font.setWeight(QFont::DemiBold);

    QPainter painter(this);
    painter.setRenderHint(QPainter::Antialiasing, true);
    painter.setRenderHint(QPainter::TextAntialiasing, true);
    painter.setFont(font);

    const auto draw_label = [&](const QVector3D& position, const QString& text, const QColor& color, const qreal outline, const QPointF& offset) {
        QPointF screen_pos;
        if(!projectToScreen(position, screen_pos)) return;

        screen_pos += offset;

        const QFontMetricsF metrics(font);
        const auto x = screen_pos.x() - metrics.horizontalAdvance(text) * .5;
        const auto y = screen_pos.y() + (metrics.ascent() - metrics.descent()) * .5;

        QPainterPath path;
        path.addText(x, y, font, text);
        painter.strokePath(path, QPen(halo_color, outline, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
        painter.fillPath(path, color);
    };

    const auto shift = QVector3D{Size.XSHIFT, Size.YSHIFT, Size.ZSHIFT};

    if(Switch.NODE_LABEL)
        for(const auto& [fst, snd] : node_pool) draw_label(snd.position + shift, QString::number(fst), text_color, 3.0, QPointF(7.0, -7.0));

    if(Switch.ELEMENT_LABEL)
        for(const auto& [fst, snd] : element_pool) {
            if(snd.type == Database::Element::Type::Wall && !Switch.WALL) continue;
            if(snd.type == Database::Element::Type::Frame && !Switch.FRAME) continue;
            if(snd.type == Database::Element::Type::Brace && !Switch.BRACE) continue;

            QVector3D position(0, 0, 0);
            auto counter = 0.f;
            for(auto& I : snd.encoding) {
                position += node_pool.at(I).position;
                counter += 1.f;
            }
            if(counter > 0.f) draw_label(position / counter + shift, QString::number(fst), text_color, 3.0, QPointF{});
        }

    if(Switch.AXIS) {
        const auto axis = std::max(Size.AXIS, 1.f);
        const auto x_color = light_bg ? QColor(185, 28, 28) : QColor(248, 113, 113);
        const auto y_color = light_bg ? QColor(21, 128, 61) : QColor(74, 222, 128);
        const auto z_color = light_bg ? QColor(29, 78, 216) : QColor(96, 165, 250);

        draw_label(QVector3D{axis * 1.04f, 0.f, 0.f}, QStringLiteral("X"), x_color, 3.0, QPointF{});
        draw_label(QVector3D{0.f, axis * 1.04f, 0.f}, QStringLiteral("Y"), y_color, 3.0, QPointF{});
        draw_label(QVector3D{0.f, 0.f, axis * 1.04f}, QStringLiteral("Z"), z_color, 3.0, QPointF{});
    }

    painter.end();
}

void ModelRenderer::paintBC() {
    std::vector<GLfloat> data;
    std::vector<GLenum> type;

    const auto& node_pool = model_ptr->getNodePool();

    auto bc_num = 0;

    for(const auto& [fst, snd] : node_pool) {
        if(snd.fixity.at(0) || snd.fixity.at(3)) ++bc_num;
        if(snd.fixity.at(1) || snd.fixity.at(4)) ++bc_num;
        if(snd.fixity.at(2) || snd.fixity.at(5)) ++bc_num;
    }

    data.reserve(24llu * bc_num);
    type.reserve(bc_num);

    for(const auto& [fst, snd] : node_pool) {
        if(snd.fixity.at(0) && snd.fixity.at(3)) {
            appendFixX(data, snd.position);
            type.emplace_back(GL_QUADS);
        }
        else if(snd.fixity.at(0)) {
            appendFixX(data, snd.position);
            type.emplace_back(GL_LINE_LOOP);
        }
        else if(snd.fixity.at(3)) {
            appendFixRX(data, snd.position);
            type.emplace_back(GL_LINE_LOOP);
        }

        if(snd.fixity.at(1) && snd.fixity.at(4)) {
            appendFixY(data, snd.position);
            type.emplace_back(GL_QUADS);
        }
        else if(snd.fixity.at(1)) {
            appendFixY(data, snd.position);
            type.emplace_back(GL_LINE_LOOP);
        }
        else if(snd.fixity.at(4)) {
            appendFixRY(data, snd.position);
            type.emplace_back(GL_LINE_LOOP);
        }

        if(snd.fixity.at(2) && snd.fixity.at(5)) {
            appendFixZ(data, snd.position);
            type.emplace_back(GL_QUADS);
        }
        else if(snd.fixity.at(2)) {
            appendFixZ(data, snd.position);
            type.emplace_back(GL_LINE_LOOP);
        }
        else if(snd.fixity.at(5)) {
            appendFixRZ(data, snd.position);
            type.emplace_back(GL_LINE_LOOP);
        }
    }

    m_buffer.bind();

    m_buffer.allocate(data.data(), sizeof(GLfloat) * static_cast<int>(data.size()));

    for(auto I = 0llu, J = 0llu; I < data.size(); I += 24, ++J) {
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), reinterpret_cast<void*>(I * sizeof(GLfloat)));
        glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), reinterpret_cast<void*>((3 + I) * sizeof(GLfloat)));

        glDrawArrays(type[J], 0, static_cast<GLsizei>(4));
    }

    m_buffer.release();
}

void ModelRenderer::paintLoad() {
    std::vector<GLfloat> data;

    auto load_num = 0;

    const auto& node_pool = model_ptr->getNodePool();

    for(const auto& [fst, snd] : node_pool) {
        if(snd.load.at(0) != 0.f) ++load_num;
        if(snd.load.at(1) != 0.f) ++load_num;
        if(snd.load.at(2) != 0.f) ++load_num;
    }

    data.reserve(48llu * load_num);

    for(const auto& [fst, snd] : node_pool) {
        if(snd.load.at(0) != 0.f) appendLoadX(data, snd.position, snd.load.at(0));
        if(snd.load.at(1) != 0.f) appendLoadY(data, snd.position, snd.load.at(1));
        if(snd.load.at(2) != 0.f) appendLoadZ(data, snd.position, snd.load.at(2));
    }

    m_buffer.bind();

    m_buffer.allocate(data.data(), sizeof(GLfloat) * static_cast<int>(data.size()));

    for(auto I = 0llu, J = 0llu; I < data.size(); I += 48, ++J) {
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), reinterpret_cast<void*>(I * sizeof(GLfloat)));
        glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), reinterpret_cast<void*>((3 + I) * sizeof(GLfloat)));

        glDrawArrays(GL_LINE_STRIP, 0, static_cast<GLsizei>(8));
    }

    m_buffer.release();
}

void ModelRenderer::paintMass() {
    std::vector<GLfloat> node_data;

    const auto& node_pool = model_ptr->getNodePool();

    node_data.reserve(6 * node_pool.size());

    for(auto& [fst, snd] : node_pool)
        if(snd.mass > 0.) {
            node_data.emplace_back(snd.position.x());
            node_data.emplace_back(snd.position.y());
            node_data.emplace_back(snd.position.z());
            node_data.emplace_back(Color.MASS.redF());
            node_data.emplace_back(Color.MASS.greenF());
            node_data.emplace_back(Color.MASS.blueF());
        }

    if(node_data.size() == 0) return;

    glPointSize(Size.MASS);

    m_buffer.bind();

    m_buffer.allocate(node_data.data(), sizeof(GLfloat) * static_cast<int>(node_data.size()));

    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), nullptr);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(GLfloat), reinterpret_cast<void*>(3 * sizeof(GLfloat)));

    glDrawArrays(GL_POINTS, 0, static_cast<GLsizei>(node_data.size() / 6));

    m_buffer.release();

    glPointSize(Size.PT);
}

void ModelRenderer::appendFixX(std::vector<GLfloat>& data, const QVector3D& position) const {
    const auto& x = position.x();
    const auto& y = position.y();
    const auto& z = position.z();

    data.emplace_back(x);
    data.emplace_back(y - Size.BC);
    data.emplace_back(z - Size.BC);
    appendFixColor(data);

    data.emplace_back(x);
    data.emplace_back(y + Size.BC);
    data.emplace_back(z - Size.BC);
    appendFixColor(data);

    data.emplace_back(x);
    data.emplace_back(y + Size.BC);
    data.emplace_back(z + Size.BC);
    appendFixColor(data);

    data.emplace_back(x);
    data.emplace_back(y - Size.BC);
    data.emplace_back(z + Size.BC);
    appendFixColor(data);
}

void ModelRenderer::appendFixY(std::vector<GLfloat>& data, const QVector3D& position) const {
    const auto& x = position.x();
    const auto& y = position.y();
    const auto& z = position.z();

    data.emplace_back(x - Size.BC);
    data.emplace_back(y);
    data.emplace_back(z - Size.BC);
    appendFixColor(data);

    data.emplace_back(x + Size.BC);
    data.emplace_back(y);
    data.emplace_back(z - Size.BC);
    appendFixColor(data);

    data.emplace_back(x + Size.BC);
    data.emplace_back(y);
    data.emplace_back(z + Size.BC);
    appendFixColor(data);

    data.emplace_back(x - Size.BC);
    data.emplace_back(y);
    data.emplace_back(z + Size.BC);
    appendFixColor(data);
}

void ModelRenderer::appendFixZ(std::vector<GLfloat>& data, const QVector3D& position) const {
    const auto& x = position.x();
    const auto& y = position.y();
    const auto& z = position.z();

    data.emplace_back(x - Size.BC);
    data.emplace_back(y - Size.BC);
    data.emplace_back(z);
    appendFixColor(data);

    data.emplace_back(x - Size.BC);
    data.emplace_back(y + Size.BC);
    data.emplace_back(z);
    appendFixColor(data);

    data.emplace_back(x + Size.BC);
    data.emplace_back(y + Size.BC);
    data.emplace_back(z);
    appendFixColor(data);

    data.emplace_back(x + Size.BC);
    data.emplace_back(y - Size.BC);
    data.emplace_back(z);
    appendFixColor(data);
}

void ModelRenderer::appendFixRX(std::vector<GLfloat>& data, const QVector3D& position) const {
    const auto& x = position.x();
    const auto& y = position.y();
    const auto& z = position.z();

    data.emplace_back(x);
    data.emplace_back(y - Size.BC);
    data.emplace_back(z);
    appendFixColor(data);

    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z + Size.BC);
    appendFixColor(data);

    data.emplace_back(x);
    data.emplace_back(y + Size.BC);
    data.emplace_back(z);
    appendFixColor(data);

    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z - Size.BC);
    appendFixColor(data);
}

void ModelRenderer::appendFixRY(std::vector<GLfloat>& data, const QVector3D& position) const {
    const auto& x = position.x();
    const auto& y = position.y();
    const auto& z = position.z();

    data.emplace_back(x - Size.BC);
    data.emplace_back(y);
    data.emplace_back(z);
    appendFixColor(data);

    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z + Size.BC);
    appendFixColor(data);

    data.emplace_back(x + Size.BC);
    data.emplace_back(y);
    data.emplace_back(z);
    appendFixColor(data);

    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z - Size.BC);
    appendFixColor(data);
}

void ModelRenderer::appendFixRZ(std::vector<GLfloat>& data, const QVector3D& position) const {
    const auto& x = position.x();
    const auto& y = position.y();
    const auto& z = position.z();

    data.emplace_back(x - Size.BC);
    data.emplace_back(y);
    data.emplace_back(z);
    appendFixColor(data);

    data.emplace_back(x);
    data.emplace_back(y + Size.BC);
    data.emplace_back(z);
    appendFixColor(data);

    data.emplace_back(x + Size.BC);
    data.emplace_back(y);
    data.emplace_back(z);
    appendFixColor(data);

    data.emplace_back(x);
    data.emplace_back(y - Size.BC);
    data.emplace_back(z);
    appendFixColor(data);
}

void ModelRenderer::appendFixColor(std::vector<GLfloat>& data) const {
    data.emplace_back(Color.BC.redF());
    data.emplace_back(Color.BC.greenF());
    data.emplace_back(Color.BC.blueF());
}

void ModelRenderer::appendLoadX(std::vector<GLfloat>& data, const QVector3D& position, const float load) const {
    const auto& x = position.x();
    const auto& y = position.y();
    const auto& z = position.z();

    const auto size = load > 0.f ? -Size.LOAD : Size.LOAD;
    const auto size_2 = 2 * size;
    const auto size_6 = 6 * size;

    data.emplace_back(x + size_6);
    data.emplace_back(y);
    data.emplace_back(z);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z);
    appendLoadColor(data);
    data.emplace_back(x + size_2);
    data.emplace_back(y + size);
    data.emplace_back(z);
    appendLoadColor(data);
    data.emplace_back(x + size_2);
    data.emplace_back(y - size);
    data.emplace_back(z);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z);
    appendLoadColor(data);
    data.emplace_back(x + size_2);
    data.emplace_back(y);
    data.emplace_back(z + size);
    appendLoadColor(data);
    data.emplace_back(x + size_2);
    data.emplace_back(y);
    data.emplace_back(z - size);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z);
    appendLoadColor(data);
}

void ModelRenderer::appendLoadY(std::vector<GLfloat>& data, const QVector3D& position, const float load) const {
    const auto& x = position.x();
    const auto& y = position.y();
    const auto& z = position.z();

    const auto size = load > 0.f ? -Size.LOAD : Size.LOAD;
    const auto size_2 = 2 * size;
    const auto size_6 = 6 * size;

    data.emplace_back(x);
    data.emplace_back(y + size_6);
    data.emplace_back(z);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z);
    appendLoadColor(data);
    data.emplace_back(x + size);
    data.emplace_back(y + size_2);
    data.emplace_back(z);
    appendLoadColor(data);
    data.emplace_back(x - size);
    data.emplace_back(y + size_2);
    data.emplace_back(z);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y + size_2);
    data.emplace_back(z + size);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y + size_2);
    data.emplace_back(z - size);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z);
    appendLoadColor(data);
}

void ModelRenderer::appendLoadZ(std::vector<GLfloat>& data, const QVector3D& position, const float load) const {
    const auto& x = position.x();
    const auto& y = position.y();
    const auto& z = position.z();

    const auto size = load > 0.f ? -Size.LOAD : Size.LOAD;
    const auto size_2 = 2 * size;
    const auto size_6 = 6 * size;

    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z + size_6);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y + size);
    data.emplace_back(z + size_2);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y - size);
    data.emplace_back(z + size_2);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z);
    appendLoadColor(data);
    data.emplace_back(x + size);
    data.emplace_back(y);
    data.emplace_back(z + size_2);
    appendLoadColor(data);
    data.emplace_back(x - size);
    data.emplace_back(y);
    data.emplace_back(z + size_2);
    appendLoadColor(data);
    data.emplace_back(x);
    data.emplace_back(y);
    data.emplace_back(z);
    appendLoadColor(data);
}

void ModelRenderer::appendLoadRX(std::vector<GLfloat>&, const QVector3D&, float) {}

void ModelRenderer::appendLoadRY(std::vector<GLfloat>&, const QVector3D&, float) {}

void ModelRenderer::appendLoadRZ(std::vector<GLfloat>&, const QVector3D&, float) {}

void ModelRenderer::appendLoadColor(std::vector<GLfloat>& data) const {
    data.emplace_back(Color.LOAD.redF());
    data.emplace_back(Color.LOAD.greenF());
    data.emplace_back(Color.LOAD.blueF());
}

void ModelRenderer::mousePressEvent(QMouseEvent* event) { m_last_pos = event->pos(); }

void ModelRenderer::mouseMoveEvent(QMouseEvent* event) {
    const auto dx = static_cast<float>(event->pos().x() - m_last_pos.x());
    const auto dy = static_cast<float>(event->pos().y() - m_last_pos.y());

    if(event->buttons() & Qt::LeftButton) {
        setViewXR(View.XR + .5f * dy);
        setViewYR(View.YR + .5f * dx);
    }
    else if(event->buttons() & Qt::RightButton) {
        setViewXR(View.XR + .5f * dy);
        setViewZR(View.ZR + .5f * dx);
    }
    else if(event->buttons() & Qt::MiddleButton) {
        setViewXT(View.XT + .002f * dx * View.ZT);
        setViewYT(View.YT + .002f * dy * View.ZT);
    }

    m_last_pos = event->pos();

    repaint();
}

void ModelRenderer::wheelEvent(QWheelEvent* event) {
    setViewZT(View.ZT + View.ZT * static_cast<float>(event->angleDelta().y()) * .002f);

    repaint();
}

void ModelRenderer::setPlane() {
    QVector3D min_pos(std::numeric_limits<float>::max(), std::numeric_limits<float>::max(), std::numeric_limits<float>::max());
    QVector3D max_pos(std::numeric_limits<float>::lowest(), std::numeric_limits<float>::lowest(), std::numeric_limits<float>::lowest());

    const auto& node_pool = model_ptr->getNodePool();

    for(const auto& [fst, snd] : node_pool) {
        min_pos.setX(std::min(min_pos.x(), snd.position.x()));
        min_pos.setY(std::min(min_pos.y(), snd.position.y()));
        min_pos.setZ(std::min(min_pos.z(), snd.position.z()));
        max_pos.setX(std::max(max_pos.x(), snd.position.x()));
        max_pos.setY(std::max(max_pos.y(), snd.position.y()));
        max_pos.setZ(std::max(max_pos.z(), snd.position.z()));
    }

    const auto radius = node_pool.empty() ? 0.f : .5f * (max_pos - min_pos).length();
    const auto dist = std::fabs(View.ZT);

    View.NEAR_PLANE = std::max(.1f, (dist > radius ? .5f * (dist - radius) : dist * .01f));
    View.FAR_PLANE = std::max(View.NEAR_PLANE + 1.f, 1.5f * (dist + radius));
}
