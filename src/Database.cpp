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

#include "Database.h"

#include <QFile>
#include <QRegularExpression>
#include <QSaveFile>
#include <QStringList>

#include <algorithm>
#include <cmath>
#include <unordered_set>
#include <utility>

namespace {
    constexpr auto max_record_count = 1000000;

    bool parse_non_negative_double(const QString& text, double& value) {
        auto ok = false;
        const auto parsed = text.trimmed().toDouble(&ok);
        if(!ok || !std::isfinite(parsed) || parsed < 0.) return false;
        value = parsed;
        return true;
    }

    bool parse_float(const double value, float& result) {
        const auto converted = static_cast<float>(value);
        if(!std::isfinite(converted)) return false;
        result = converted;
        return true;
    }

    bool is_valid_quadrature(const int order) { return order >= 2 && order <= 16; }

    bool is_finite_vector(const QVector<double>& values) {
        return std::all_of(values.cbegin(), values.cend(), [](const double value) { return std::isfinite(value); });
    }
} // namespace

const std::unordered_map<int, Database::Node>& Database::getNodePool() const { return node_pool; }

const std::unordered_map<int, Database::WallSection>& Database::getWallSectionPool() const { return wall_section_pool; }

const std::unordered_map<int, Database::FrameSection>& Database::getFrameSectionPool() const { return frame_section_pool; }

const std::unordered_map<int, Database::Element>& Database::getElementPool() const { return element_pool; }

void Database::replaceWith(Database&& other) {
    const auto next_revision = std::max(revision, other.revision) + 1;
    *this = std::move(other);
    revision = next_revision;
}

QVector<int> Database::getNodeTag() const {
    QVector<int> pool;

    pool.reserve(static_cast<int>(node_pool.size()));
    for(auto& [fst, snd] : node_pool) pool.append(fst);
    std::sort(pool.begin(), pool.end());

    return pool;
}

QVector<int> Database::getWallSectionTag() const {
    QVector<int> pool;

    pool.reserve(static_cast<int>(wall_section_pool.size()));
    for(auto& [fst, snd] : wall_section_pool) pool.append(fst);
    std::sort(pool.begin(), pool.end());

    return pool;
}

QVector<int> Database::getFrameSectionTag() const {
    QVector<int> pool;

    pool.reserve(static_cast<int>(frame_section_pool.size()));
    for(auto& [fst, snd] : frame_section_pool) pool.append(fst);
    std::sort(pool.begin(), pool.end());

    return pool;
}

QVector<int> Database::getElementTag() const {
    QVector<int> pool;

    pool.reserve(static_cast<int>(element_pool.size()));
    for(auto& [fst, snd] : element_pool) pool.append(fst);
    std::sort(pool.begin(), pool.end());

    return pool;
}

int Database::getNextNodeTag() {
    auto tag = 0;

    for(auto& [fst, snd] : node_pool)
        if(fst > tag) tag = fst;

    return tag + 1;
}

int Database::getNextWallSectionTag() {
    auto tag = 0;

    for(auto& [fst, snd] : wall_section_pool)
        if(fst > tag) tag = fst;

    return tag + 1;
}

int Database::getNextFrameSectionTag() {
    auto tag = 0;

    for(auto& [fst, snd] : frame_section_pool)
        if(fst > tag) tag = fst;

    return tag + 1;
}

int Database::getNextElementTag() {
    auto tag = 0;

    for(auto& [fst, snd] : element_pool)
        if(fst > tag) tag = fst;

    return tag + 1;
}

bool Database::removeNode(const int T) {
    auto element_removed = false;
    auto I = element_pool.begin();
    while(I != element_pool.end()) {
        if(I->second.encoding.count(T) > 0) {
            I = element_pool.erase(I);
            element_removed = true;
        }
        else
            ++I;
    }

    const auto removed = 1 == node_pool.erase(T);
    if(removed || element_removed) bumpRevision();
    return removed;
}

bool Database::removeWallSection(const int T) {
    auto element_removed = false;
    auto I = element_pool.begin();
    while(I != element_pool.end()) {
        if(I->second.type == Element::Type::Wall && I->second.section_tag == T) {
            I = element_pool.erase(I);
            element_removed = true;
        }
        else
            ++I;
    }

    const auto removed = 1 == wall_section_pool.erase(T);
    if(removed || element_removed) bumpRevision();
    return removed || element_removed;
}

bool Database::removeFrameSection(const int T) {
    auto element_removed = false;
    auto I = element_pool.begin();
    while(I != element_pool.end()) {
        if(I->second.type != Element::Type::Wall && I->second.section_tag == T) {
            I = element_pool.erase(I);
            element_removed = true;
        }
        else
            ++I;
    }

    const auto removed = 1 == frame_section_pool.erase(T);
    if(removed || element_removed) bumpRevision();
    return removed || element_removed;
}

bool Database::removeElement(const int T) {
    const auto removed = 1 == element_pool.erase(T);
    if(removed) bumpRevision();
    return removed;
}

bool Database::changePosition(const int tag, QVector3D&& position) {
    const auto it = node_pool.find(tag);
    if(it == node_pool.end() || it->second.position == position) return false;
    if(!std::isfinite(position.x()) || !std::isfinite(position.y()) || !std::isfinite(position.z())) return false;
    it->second.position = position;
    bumpRevision();
    return true;
}

bool Database::changeFixity(const int tag, QVector<bool>&& fixity) {
    if(fixity.size() != 6) return false;
    const auto it = node_pool.find(tag);
    if(it == node_pool.end() || it->second.fixity == fixity) return false;
    it->second.fixity = std::move(fixity);
    bumpRevision();
    return true;
}

bool Database::changeLoad(const int tag, QVector<double>&& load) {
    if(load.size() != 6 || !is_finite_vector(load)) return false;
    const auto it = node_pool.find(tag);
    if(it == node_pool.end() || it->second.load == load) return false;
    it->second.load = std::move(load);
    bumpRevision();
    return true;
}

bool Database::changeMass(const int tag, const double mass) {
    if(!std::isfinite(mass) || mass < 0.) return false;
    const auto it = node_pool.find(tag);
    if(it == node_pool.end() || it->second.mass == mass) return false;
    it->second.mass = mass;
    bumpRevision();
    return true;
}

bool Database::changeDisplacement(const int tag, QVector<double>&& displacement) {
    if(displacement.size() != 6 || !is_finite_vector(displacement)) return false;
    const auto it = node_pool.find(tag);
    if(it == node_pool.end() || it->second.displacement == displacement) return false;
    it->second.displacement = std::move(displacement);
    bumpRevision();
    return true;
}

bool Database::changeSection(const int ele, const int sec) {
    const auto it = element_pool.find(ele);
    if(it == element_pool.end()) return false;

    if(it->second.type == Element::Type::Wall) {
        if(wall_section_pool.find(sec) == wall_section_pool.end()) return false;
    }
    else if(frame_section_pool.find(sec) == frame_section_pool.end())
        return false;

    if(it->second.section_tag == sec) return false;
    it->second.section_tag = sec;
    bumpRevision();
    return true;
}

bool Database::changeUnit(const int F) {
    if(F < 1 || F > 3 || F == unit_system) return false;
    unit_system = F;
    bumpRevision();
    return true;
}

bool Database::changeAnalysisType(const int F) {
    if((F != 0 && F != 1) || F == analysis_type) return false;
    analysis_type = F;
    bumpRevision();
    return true;
}

bool Database::changeDamping(const QString& F) {
    auto value = 0.;
    if(!parse_non_negative_double(F, value) || value == damping_ratio) return false;
    damping_ratio = value;
    bumpRevision();
    return true;
}

bool Database::changePeriod(const QString& F) {
    auto value = 0.;
    if(!parse_non_negative_double(F, value) || value == natural_period) return false;
    natural_period = value;
    bumpRevision();
    return true;
}

bool Database::changeScale(const QString& F) {
    auto value = 0.;
    if(!parse_non_negative_double(F, value) || value == scale_factor) return false;
    scale_factor = value;
    bumpRevision();
    return true;
}

bool Database::changeAccxRecord(const QString& F) {
    const auto record = F.trimmed();
    if(record == acc_record[0]) return false;
    acc_record[0] = record;
    bumpRevision();
    return true;
}

bool Database::changeAccyRecord(const QString& F) {
    const auto record = F.trimmed();
    if(record == acc_record[1]) return false;
    acc_record[1] = record;
    bumpRevision();
    return true;
}

bool Database::changeQuadratureFrame(const int index, const int order) {
    if(index < 0 || index >= quadrature_frame.size() || !is_valid_quadrature(order) || quadrature_frame.at(index) == order) return false;
    quadrature_frame[index] = order;
    bumpRevision();
    return true;
}

bool Database::changeQuadratureWall(const int index, const int order) {
    if(index < 0 || index >= quadrature_wall.size() || !is_valid_quadrature(order) || quadrature_wall.at(index) == order) return false;
    quadrature_wall[index] = order;
    bumpRevision();
    return true;
}

bool Database::changeTolerance(const int index, const QString& F) {
    auto value = 0.;
    if(index < 0 || index >= tolerance.size() || !parse_non_negative_double(F, value) || tolerance.at(index) == value) return false;
    tolerance[index] = value;
    bumpRevision();
    return true;
}

bool Database::splitElement(const int tag, const int segment) {
    if(segment < 2) return false;

    const auto it_element = element_pool.find(tag);
    if(it_element == element_pool.end() || it_element->second.encoding.size() < 2) return false;

    // Work on copies because inserting nodes/elements may rehash the pools.
    const auto original = it_element->second;
    const auto it_i = node_pool.find(original.encoding.at(0));
    const auto it_j = node_pool.find(original.encoding.at(1));
    if(it_i == node_pool.end() || it_j == node_pool.end()) return false;

    const auto coor_i = it_i->second.position;
    const auto coor_j = it_j->second.position;

    const auto base_node_tag = getNextNodeTag();
    for(auto I = 1; I < segment; ++I) {
        const auto ratio = static_cast<float>(I) / static_cast<float>(segment);
        const auto position = ratio * (coor_j - coor_i) + coor_i;
        if(!add<Node>(base_node_tag + I - 1, Node{QVector3D{position.x(), position.y(), position.z()}})) return false;
    }

    auto element_copy = original;
    element_copy.highlighted = false;

    const auto base_element_tag = getNextElementTag();

    auto first_element = element_copy;
    first_element.encoding[1] = base_node_tag;
    if(!add<Element>(base_element_tag, std::move(first_element))) return false;

    auto last_element = element_copy;
    last_element.encoding[0] = base_node_tag + segment - 2;
    if(!add<Element>(base_element_tag + 1, std::move(last_element))) return false;

    for(auto I = 0; I < segment - 2; ++I) {
        auto middle_element = element_copy;
        middle_element.encoding[0] = base_node_tag + I;
        middle_element.encoding[1] = base_node_tag + I + 1;
        if(!add<Element>(base_element_tag + 2 + I, std::move(middle_element))) return false;
    }

    removeElement(tag);
    return true;
}

bool Database::removeElement() {
    if(element_pool.empty()) return false;
    element_pool.clear();
    bumpRevision();
    return true;
}

bool Database::loadModel(const QString& file_name) {
    QFile file(file_name);
    if(!file.open(QIODevice::ReadOnly | QIODevice::Text)) return false;

    QTextStream script(&file);

    auto tokenize = [](const QString& line) {
        return line.split(QRegularExpression("\\s+"), Qt::SkipEmptyParts);
    };

    // Read the next logical line, dropping comments and blank lines.
    auto read_line = [&](QStringList& tokens) {
        while(!script.atEnd()) {
            tokens = tokenize(remove_comment(script.readLine()));
            if(!tokens.isEmpty()) return true;
        }
        return false;
    };

    // Read a raw (non-empty) line for file names, which are free-form strings.
    auto read_raw_line = [&](QString& value) {
        while(!script.atEnd()) {
            value = script.readLine().trimmed();
            if(!value.isEmpty()) return true;
        }
        return false;
    };

    auto read_row = [&](const int count, QStringList& tokens) {
        return read_line(tokens) && tokens.size() >= count;
    };

    auto parse_int = [](const QString& text, int& value) {
        auto ok = false;
        const auto parsed = text.toInt(&ok);
        if(!ok) return false;
        value = parsed;
        return true;
    };

    auto parse_double = [](const QString& text, double& value) {
        auto ok = false;
        const auto parsed = text.toDouble(&ok);
        if(!ok || !std::isfinite(parsed)) return false;
        value = parsed;
        return true;
    };

    auto read_ints = [&](const int count, QVector<int>& values) {
        QStringList tokens;
        if(!read_row(count, tokens)) return false;
        values.resize(count);
        for(auto i = 0; i < count; ++i)
            if(!parse_int(tokens.at(i), values[i])) return false;
        return true;
    };

    auto read_doubles = [&](const int count, QVector<double>& values) {
        QStringList tokens;
        if(!read_row(count, tokens)) return false;
        values.resize(count);
        for(auto i = 0; i < count; ++i)
            if(!parse_double(tokens.at(i), values[i])) return false;
        return true;
    };

    // Parse into a fresh database and only commit on success (transactional).
    Database loaded;
    QStringList tokens;
    QVector<int> int_values;
    QVector<double> double_values;

    // Title
    if(!read_line(tokens)) return false;

    // Quadrature orders
    if(!read_ints(3, int_values) || !std::all_of(int_values.cbegin(), int_values.cend(), is_valid_quadrature)) return false;
    loaded.quadrature_frame = int_values;
    if(!read_ints(2, int_values) || !std::all_of(int_values.cbegin(), int_values.cend(), is_valid_quadrature)) return false;
    loaded.quadrature_wall = int_values;

    // Unit system
    auto unit = 0;
    if(!read_row(1, tokens) || !parse_int(tokens.at(0), unit) || unit < 1 || unit > 3) return false;
    loaded.unit_system = unit;

    // Analysis type
    auto analysis = 0;
    if(!read_row(1, tokens) || !parse_int(tokens.at(0), analysis) || (analysis != 0 && analysis != 1)) return false;
    loaded.analysis_type = analysis;

    // Acceleration record flags
    auto accx_flag = 0;
    auto accy_flag = 0;
    if(!read_row(1, tokens) || !parse_int(tokens.at(0), accx_flag) || (accx_flag != 0 && accx_flag != 1)) return false;
    if(!read_row(1, tokens) || !parse_int(tokens.at(0), accy_flag) || (accy_flag != 0 && accy_flag != 1)) return false;

    // Damping ratio and fundamental period
    if(!read_doubles(2, double_values)) return false;
    if(double_values.at(0) < 0. || double_values.at(1) <= 0.) return false;
    loaded.damping_ratio = double_values.at(0);
    loaded.natural_period = double_values.at(1);

    // Acceleration scale factor
    auto scale = 0.;
    if(!read_row(1, tokens) || !parse_double(tokens.at(0), scale) || scale < 0.) return false;
    loaded.scale_factor = scale;

    if(accx_flag) {
        QString name;
        if(!read_raw_line(name)) return false;
        loaded.acc_record[0] = name;
    }
    if(accy_flag) {
        QString name;
        if(!read_raw_line(name)) return false;
        loaded.acc_record[1] = name;
    }

    // Entity counts
    if(!read_ints(6, int_values)) return false;
    for(const auto count : int_values)
        if(count < 0 || count > max_record_count) return false;

    const auto node_num = int_values.at(0);
    const auto beam_num = int_values.at(1);
    const auto brace_num = int_values.at(2);
    const auto wall_num = int_values.at(3);
    const auto frame_type_num = int_values.at(4);
    const auto wall_type_num = int_values.at(5);

    // Nodes
    for(auto i = 0; i < node_num; ++i) {
        QStringList row;
        if(!read_row(4, row)) return false;

        auto tag = 0;
        auto x = 0.;
        auto y = 0.;
        auto z = 0.;
        if(!parse_int(row.at(0), tag) || tag <= 0) return false;
        if(!parse_double(row.at(1), x) || !parse_double(row.at(2), y) || !parse_double(row.at(3), z)) return false;

        auto fx = 0.f;
        auto fy = 0.f;
        auto fz = 0.f;
        if(!parse_float(x, fx) || !parse_float(y, fy) || !parse_float(z, fz)) return false;

        if(!loaded.node_pool.emplace(tag, Database::Node{QVector3D{fx, fy, fz}}).second) return false;
    }

    // Frame sections
    for(auto i = 0; i < frame_type_num; ++i) {
        QStringList row;
        if(!read_row(5, row)) return false;

        const auto& type_text = row.at(0);
        if(type_text != "1" && type_text != "2" && type_text != "Wood" && type_text != "Steel") return false;

        QVector<double> parameter(4, 0.);
        for(auto p = 0; p < 4; ++p)
            if(!parse_double(row.at(1 + p), parameter[p])) return false;

        if(!loaded.frame_section_pool.emplace(i + 1, Database::FrameSection{type_text, std::move(parameter)}).second) return false;
    }

    // Wall sections (three rows of six parameters)
    for(auto i = 0; i < wall_type_num; ++i) {
        QVector<double> parameter;
        parameter.reserve(18);
        for(auto row_index = 0; row_index < 3; ++row_index) {
            QVector<double> row;
            if(!read_doubles(6, row)) return false;
            parameter += row;
        }
        if(!loaded.wall_section_pool.emplace(i + 1, Database::WallSection{std::move(parameter)}).second) return false;
    }

    // Beams
    for(auto i = 0; i < beam_num; ++i) {
        QStringList row;
        if(!read_row(5, row)) return false;

        auto tag = 0;
        auto type = 0;
        auto node_i = 0;
        auto node_j = 0;
        auto section = 0;
        if(!parse_int(row.at(0), tag) || !parse_int(row.at(1), type) || !parse_int(row.at(2), node_i) || !parse_int(row.at(3), node_j) || !parse_int(row.at(4), section)) return false;
        (void)tag;
        (void)type;
        if(loaded.frame_section_pool.find(section) == loaded.frame_section_pool.end()) return false;
        if(!loaded.node_pool.count(node_i) || !loaded.node_pool.count(node_j) || node_i == node_j) return false;
        if(!loaded.element_pool.emplace(loaded.getNextElementTag(), Database::Element{section, QVector<int>{node_i, node_j}, "Frame", 0}).second) return false;
    }

    // Braces
    for(auto i = 0; i < brace_num; ++i) {
        QStringList row;
        if(!read_row(5, row)) return false;

        auto tag = 0;
        auto type = 0;
        auto node_i = 0;
        auto node_j = 0;
        auto section = 0;
        if(!parse_int(row.at(0), tag) || !parse_int(row.at(1), type) || !parse_int(row.at(2), node_i) || !parse_int(row.at(3), node_j) || !parse_int(row.at(4), section)) return false;
        (void)tag;
        (void)type;
        if(loaded.frame_section_pool.find(section) == loaded.frame_section_pool.end()) return false;
        if(!loaded.node_pool.count(node_i) || !loaded.node_pool.count(node_j) || node_i == node_j) return false;
        if(!loaded.element_pool.emplace(loaded.getNextElementTag(), Database::Element{section, QVector<int>{node_i, node_j}, "Brace", 0}).second) return false;
    }

    // Walls
    for(auto i = 0; i < wall_num; ++i) {
        QStringList row;
        if(!read_row(5, row)) return false;

        auto tag = 0;
        auto node_i = 0;
        auto node_j = 0;
        auto section = 0;
        auto orient = 0;
        if(!parse_int(row.at(0), tag) || !parse_int(row.at(1), node_i) || !parse_int(row.at(2), node_j) || !parse_int(row.at(3), section) || !parse_int(row.at(4), orient)) return false;
        (void)tag;
        if(orient != 1 && orient != 2) return false;
        if(loaded.wall_section_pool.find(section) == loaded.wall_section_pool.end()) return false;
        if(!loaded.node_pool.count(node_i) || !loaded.node_pool.count(node_j) || node_i == node_j) return false;
        if(!loaded.element_pool.emplace(loaded.getNextElementTag(), Database::Element{section, QVector<int>{node_i, node_j}, "Wall", orient}).second) return false;
    }

    // Point masses
    auto mass_num = 0;
    if(!read_row(1, tokens) || !parse_int(tokens.at(0), mass_num) || mass_num < 0 || mass_num > max_record_count) return false;
    for(auto i = 0; i < mass_num; ++i) {
        QStringList row;
        if(!read_row(3, row)) return false;

        auto index = 0;
        auto node = 0;
        auto mass = 0.;
        if(!parse_int(row.at(0), index) || !parse_int(row.at(1), node) || !parse_double(row.at(2), mass)) return false;
        (void)index;
        const auto it = loaded.node_pool.find(node);
        if(it == loaded.node_pool.end() || mass < 0.) return false;
        it->second.mass = mass;
    }

    // Boundary conditions
    auto bc_num = 0;
    if(!read_row(1, tokens) || !parse_int(tokens.at(0), bc_num) || bc_num < 0 || bc_num > max_record_count) return false;
    for(auto i = 0; i < bc_num; ++i) {
        QStringList row;
        if(!read_row(10, row)) return false;

        auto index = 0;
        auto node = 0;
        auto fixed_count = 0;
        auto mtb = 0;
        if(!parse_int(row.at(0), index) || !parse_int(row.at(1), node) || !parse_int(row.at(2), fixed_count) || !parse_int(row.at(3), mtb)) return false;
        (void)index;

        const auto it = loaded.node_pool.find(node);
        if(it == loaded.node_pool.end()) return false;

        QVector<bool> fixity(6, false);
        auto counted = 0;
        for(auto d = 0; d < 6; ++d) {
            auto code = 0;
            if(!parse_int(row.at(4 + d), code)) return false;
            if(code == 0) continue;
            if(code < 1 || code > 6 || fixity.at(code - 1)) return false;
            fixity[code - 1] = true;
            ++counted;
        }
        if(counted != fixed_count) return false;

        if(mtb != 0) {
            QVector<double> displacement;
            if(!read_doubles(6, displacement)) return false;
            it->second.displacement = displacement;
        }

        it->second.fixity = fixity;
    }

    // Base shear node list (validated, not stored)
    auto base_num = 0;
    if(!read_row(1, tokens) || !parse_int(tokens.at(0), base_num) || base_num < 0 || base_num > max_record_count) return false;
    auto base_seen = 0;
    while(base_seen < base_num) {
        QStringList row;
        if(!read_line(row)) return false;
        for(const auto& token : row) {
            auto tag = 0;
            if(!parse_int(token, tag) || loaded.node_pool.find(tag) == loaded.node_pool.end()) return false;
            if(++base_seen == base_num) break;
        }
    }

    // Tolerances
    QVector<double> abs_tolerance;
    if(!read_doubles(3, double_values) || !read_doubles(3, abs_tolerance)) return false;
    if(std::any_of(double_values.cbegin(), double_values.cend(), [](const double value) { return value < 0.; })) return false;
    if(std::any_of(abs_tolerance.cbegin(), abs_tolerance.cend(), [](const double value) { return value < 0.; })) return false;
    loaded.tolerance = QVector<double>{double_values.at(0), double_values.at(1), double_values.at(2), abs_tolerance.at(0), abs_tolerance.at(1), abs_tolerance.at(2)};

    replaceWith(std::move(loaded));
    return true;
}

bool Database::saveModel(const QString& file_name) {
    // Serialise a compressed copy so that the live model is never mutated by saving.
    auto output_model = *this;
    output_model.compress();

    QSaveFile file(file_name);
    if(!file.open(QIODevice::WriteOnly | QIODevice::Text)) return false;

    QTextStream output(&file);
    output.setRealNumberNotation(QTextStream::ScientificNotation);
    output.setRealNumberPrecision(3);

    output << "MODEL GENERATED BY PB3D\n";
    output << output_model.quadrature_frame.at(0) << ' ' << output_model.quadrature_frame.at(1) << ' ' << output_model.quadrature_frame.at(2) << '\n';
    output << output_model.quadrature_wall.at(0) << ' ' << output_model.quadrature_wall.at(1) << '\n';
    output << output_model.unit_system << "\n\n";
    output << output_model.analysis_type << '\n';
    output << (output_model.acc_record.at(0).isEmpty() ? 0 : 1) << '\n';
    output << (output_model.acc_record.at(1).isEmpty() ? 0 : 1) << '\n';
    output << output_model.damping_ratio << ' ' << output_model.natural_period << '\n';
    output << output_model.scale_factor << '\n';
    if(!output_model.acc_record.at(0).isEmpty()) output << output_model.acc_record.at(0) << '\n';
    if(!output_model.acc_record.at(1).isEmpty()) output << output_model.acc_record.at(1) << '\n';

    output << '\n';

    auto frame_size = 0;
    auto brace_size = 0;
    auto wall_size = 0;
    for(auto& [fst, snd] : output_model.element_pool) {
        if(snd.type == Element::Type::Frame)
            frame_size++;
        else if(snd.type == Element::Type::Brace)
            brace_size++;
        else if(snd.type == Element::Type::Wall)
            wall_size++;
    }

    output << output_model.node_pool.size() << ' ';
    output << frame_size << ' ';
    output << brace_size << ' ';
    output << wall_size << ' ';
    output << output_model.frame_section_pool.size() << ' ';
    output << output_model.wall_section_pool.size() << '\n';

    output << '\n';

    output_model.serialize<Node>(output);
    output_model.serialize<FrameSection>(output);
    output_model.serialize<WallSection>(output);
    output_model.serialize<Element>(output);

    output_model.serializeMass(output);
    output_model.serializeBC(output);

    output << output_model.tolerance.at(0) << ' ';
    output << output_model.tolerance.at(1) << ' ';
    output << output_model.tolerance.at(2) << '\n';
    output << output_model.tolerance.at(3) << ' ';
    output << output_model.tolerance.at(4) << ' ';
    output << output_model.tolerance.at(5) << '\n';

    output.flush();
    if(output.status() != QTextStream::Ok) {
        file.cancelWriting();
        return false;
    }

    return file.commit();
}

void Database::serializeMass(QTextStream& output) {
    QVector<int> mass_tags;
    for(auto& [tag, node] : node_pool)
        if(node.mass > 0.) mass_tags.append(tag);
    std::sort(mass_tags.begin(), mass_tags.end());

    output << mass_tags.size() << " ! TOTAL NUMBER OF NODES APPILED WITH MASS\n";

    for(auto i = 0; i < mass_tags.size(); ++i)
        output << (i + 1) << ' ' << mass_tags.at(i) << ' ' << node_pool.at(mass_tags.at(i)).mass << '\n';

    output << "\n";
}

void Database::serializeBC(QTextStream& output) {
    QVector<int> bc_tags;
    for(auto& [tag, node] : node_pool)
        if(node.fixity.count(true) != 0) bc_tags.append(tag);
    std::sort(bc_tags.begin(), bc_tags.end());

    output << bc_tags.size() << " ! TOTAL NUMBER OF NODES APPLIED WITH BC\n";

    for(auto i = 0; i < bc_tags.size(); ++i) {
        const auto it = node_pool.find(bc_tags.at(i));
        const auto& node = it->second;
        const auto fixed_count = node.fixity.count(true);
        const auto has_displacement = std::any_of(node.displacement.cbegin(), node.displacement.cend(), [](const double value) { return value != 0.; });

        output << (i + 1) << ' ' << bc_tags.at(i) << ' ' << fixed_count << ' ' << (has_displacement ? 1 : 0);

        for(auto d = 0; d < 6; ++d) output << ' ' << (node.fixity.value(d) ? d + 1 : 0);
        output << '\n';

        if(has_displacement) {
            for(auto d = 0; d < 6; ++d) {
                if(d != 0) output << ' ';
                output << node.displacement.value(d);
            }
            output << '\n';
        }
    }

    output << "\n";

    output << bc_tags.size() << " ! NUMBER OF NODES USED FOR CALCULATING BASE SHEAR\n";
    for(auto i = 0; i < bc_tags.size(); ++i) output << bc_tags.at(i) << (i + 1 < bc_tags.size() ? ' ' : '\n');

    output << '\n';
}

void Database::compress() {
    // Renumber entities contiguously.  All nodes are kept: isolated nodes may
    // still carry mass or boundary conditions and must not be silently dropped.
    const auto node_tags = getNodeTag();
    for(auto i = 0; i < node_tags.size(); ++i) compress_node(node_tags.at(i), i + 1);

    const auto wall_section_tags = getWallSectionTag();
    for(auto i = 0; i < wall_section_tags.size(); ++i) compress_wall_section(wall_section_tags.at(i), i + 1);

    const auto frame_section_tags = getFrameSectionTag();
    for(auto i = 0; i < frame_section_tags.size(); ++i) compress_frame_section(frame_section_tags.at(i), i + 1);

    bumpRevision();
}

void Database::compress_node(const int old_tag, const int new_tag) {
    if(old_tag == new_tag) return;

    auto t_node = node_pool.extract(old_tag);
    t_node.key() = new_tag;
    node_pool.insert(std::move(t_node));

    for(auto& [fst, snd] : element_pool) {
        if(snd.encoding.at(0) == old_tag) snd.encoding[0] = new_tag;
        if(snd.encoding.at(1) == old_tag) snd.encoding[1] = new_tag;
    }
}

void Database::compress_wall_section(const int old_tag, const int new_tag) {
    if(old_tag == new_tag) return;

    auto t_section = wall_section_pool.extract(old_tag);
    t_section.key() = new_tag;
    wall_section_pool.insert(std::move(t_section));

    for(auto& [fst, snd] : element_pool) {
        if(snd.type != Element::Type::Wall) continue;
        if(snd.section_tag == old_tag) snd.section_tag = new_tag;
    }
}

void Database::compress_frame_section(const int old_tag, const int new_tag) {
    if(old_tag == new_tag) return;

    auto t_section = frame_section_pool.extract(old_tag);
    t_section.key() = new_tag;
    frame_section_pool.insert(std::move(t_section));

    for(auto& [fst, snd] : element_pool) {
        if(snd.type == Element::Type::Wall) continue;
        if(snd.section_tag == old_tag) snd.section_tag = new_tag;
    }
}

QString Database::remove_comment(QString in) {
    in.replace(QString("\t"), QString(" "));
    in.replace(QString(","), QString(" "));
    in.remove(QRegularExpression("!.*$"));
    return in;
}

template<typename T> void Database::highlight(int, bool) { throw; }

template<> void Database::highlight<Database::Node>(const int tag, const bool highlighted) {
    const auto t_node = node_pool.find(tag);
    if(t_node == node_pool.end() || t_node->second.highlighted == highlighted) return;
    t_node->second.highlighted = highlighted;
    bumpRevision();
}

template<> void Database::highlight<Database::Element>(const int tag, const bool highlighted) {
    const auto t_element = element_pool.find(tag);
    if(t_element == element_pool.end() || t_element->second.highlighted == highlighted) return;
    t_element->second.highlighted = highlighted;
    bumpRevision();
}

template<typename T> bool Database::add(int, T&&) { throw; }

template<> bool Database::add<Database::Node>(const int tag, Node&& obj) {
    if(tag <= 0) return false;
    if(!std::isfinite(obj.position.x()) || !std::isfinite(obj.position.y()) || !std::isfinite(obj.position.z())) return false;
    if(obj.fixity.size() != 6 || obj.load.size() != 6 || obj.displacement.size() != 6) return false;

    const auto inserted = node_pool.try_emplace(tag, std::forward<Node>(obj)).second;
    if(inserted) bumpRevision();
    return inserted;
}

template<> bool Database::add<Database::WallSection>(const int tag, WallSection&& obj) {
    if(tag <= 0 || obj.parameter.size() != 18 || !is_finite_vector(obj.parameter)) return false;

    const auto inserted = wall_section_pool.try_emplace(tag, std::forward<WallSection>(obj)).second;
    if(inserted) bumpRevision();
    return inserted;
}

template<> bool Database::add<Database::FrameSection>(const int tag, FrameSection&& obj) {
    if(tag <= 0 || obj.parameter.size() != 4 || !is_finite_vector(obj.parameter)) return false;

    const auto inserted = frame_section_pool.try_emplace(tag, std::forward<FrameSection>(obj)).second;
    if(inserted) bumpRevision();
    return inserted;
}

template<> bool Database::add<Database::Element>(const int tag, Element&& obj) {
    if(tag <= 0 || obj.encoding.size() != 2 || obj.section_tag <= 0) return false;

    for(const auto node : obj.encoding)
        if(node <= 0 || node_pool.find(node) == node_pool.end()) return false;
    if(obj.encoding.at(0) == obj.encoding.at(1)) return false;

    if(obj.type == Element::Type::Wall) {
        if(obj.orient != 1 && obj.orient != 2) return false;
        if(wall_section_pool.find(obj.section_tag) == wall_section_pool.end()) return false;
    }
    else if(frame_section_pool.find(obj.section_tag) == frame_section_pool.end())
        return false;

    const auto inserted = element_pool.try_emplace(tag, std::forward<Element>(obj)).second;
    if(inserted) bumpRevision();
    return inserted;
}

template<typename T> T& Database::get(int) { throw; }

template<> Database::Node& Database::get<Database::Node>(const int tag) { return node_pool.at(tag); }

template<> Database::WallSection& Database::get<Database::WallSection>(const int tag) { return wall_section_pool.at(tag); }

template<> Database::FrameSection& Database::get<Database::FrameSection>(const int tag) { return frame_section_pool.at(tag); }

template<> Database::Element& Database::get<Database::Element>(const int tag) { return element_pool.at(tag); }

template<typename T> void Database::serialize(QTextStream&) { throw; }

template<> void Database::serialize<Database::Node>(QTextStream& output) {
    for(auto& I : getNodeTag()) {
        output << I << ' ';
        auto& snd = node_pool.at(I);
        output << snd.x() << ' ';
        output << snd.y() << ' ';
        output << snd.z() << '\n';
    }
    output << "\n";
}

template<> void Database::serialize<Database::WallSection>(QTextStream& output) {
    for(auto& I : getWallSectionTag()) {
        auto& snd = wall_section_pool.at(I);
        output << snd.parameter.at(0) << ' ';
        output << snd.parameter.at(1) << ' ';
        output << snd.parameter.at(2) << ' ';
        output << snd.parameter.at(3) << ' ';
        output << snd.parameter.at(4) << ' ';
        output << snd.parameter.at(5) << '\n';
        output << snd.parameter.at(6) << ' ';
        output << snd.parameter.at(7) << ' ';
        output << snd.parameter.at(8) << ' ';
        output << snd.parameter.at(9) << ' ';
        output << snd.parameter.at(10) << ' ';
        output << snd.parameter.at(11) << '\n';
        output << snd.parameter.at(12) << ' ';
        output << snd.parameter.at(13) << ' ';
        output << snd.parameter.at(14) << ' ';
        output << snd.parameter.at(15) << ' ';
        output << snd.parameter.at(16) << ' ';
        output << snd.parameter.at(17) << "\n\n";
    }
}

template<> void Database::serialize<Database::FrameSection>(QTextStream& output) {
    for(auto& I : getFrameSectionTag()) {
        auto& snd = frame_section_pool.at(I);
        output << static_cast<int>(snd.type) + 1 << ' ';
        output << snd.parameter.at(0) << ' ';
        output << snd.parameter.at(1) << ' ';
        output << snd.parameter.at(2) << ' ';
        output << snd.parameter.at(3) << '\n';
    }

    output << "\n";
}

template<> void Database::serialize<Database::Element>(QTextStream& output) {
    for(auto& I : getElementTag()) {
        auto& snd = element_pool.at(I);
        if(snd.type != Element::Type::Frame) continue;
        output << I << " 1 ";
        output << snd.encoding.at(0) << ' ';
        output << snd.encoding.at(1) << ' ';
        output << snd.section_tag << '\n';
    }
    output << "\n";
    for(auto& I : getElementTag()) {
        auto& snd = element_pool.at(I);
        if(snd.type != Element::Type::Brace) continue;
        output << I << " 2 ";
        output << snd.encoding.at(0) << ' ';
        output << snd.encoding.at(1) << ' ';
        output << snd.section_tag << '\n';
    }
    output << "\n";
    for(auto& I : getElementTag()) {
        auto& snd = element_pool.at(I);
        if(snd.type != Element::Type::Wall) continue;
        output << I << ' ';
        output << snd.encoding.at(0) << ' ';
        output << snd.encoding.at(1) << ' ';
        output << snd.section_tag << ' ' << snd.orient << '\n';
    }
    output << "\n";
}

Database::Element::Element(const int st, QVector<int> e, const QString& t, const int o)
    : section_tag(st)
    , encoding(std::forward<QVector<int>>(e))
    , orient(o) {
    if(t == "Wall")
        type = Type::Wall;
    else if(t == "Brace")
        type = Type::Brace;
    else if(t == "Frame")
        type = Type::Frame;
}

Database::FrameSection::FrameSection(const QString& T, QVector<double>&& P)
    : parameter(std::forward<QVector<double>>(P)) {
    if(T == "Steel" || T == "2")
        type = Type::Steel;
    else if(T == "Wood" || T == "1")
        type = Type::Wood;
}
