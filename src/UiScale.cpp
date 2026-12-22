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

#include "UiScale.h"

#include <QApplication>
#include <QSettings>
#include <algorithm>

namespace {
    int current_percent = UiScale::default_percent;
}

namespace UiScale {
    int clamp(const int percent) { return std::min(maximum_percent, std::max(minimum_percent, percent)); }

    int load() {
        QSettings settings;
        return clamp(settings.value(QStringLiteral("interface/scale"), default_percent).toInt());
    }

    void save(const int percent) {
        QSettings settings;
        settings.setValue(QStringLiteral("interface/scale"), clamp(percent));
    }

    int current() { return current_percent; }

    qreal factor() { return static_cast<qreal>(current_percent) / 100.0; }

    QFont baseFont() {
        static const QFont font = QApplication::font();
        return font;
    }

    void apply(const int percent) {
        current_percent = clamp(percent);

        auto font = baseFont();
        const auto ratio = factor();
        if(font.pointSizeF() > 0.0)
            font.setPointSizeF(font.pointSizeF() * ratio);
        else if(font.pixelSize() > 0)
            font.setPixelSize(std::max(1, qRound(font.pixelSize() * ratio)));

        QApplication::setFont(font);
    }

    int scaledPixels(const int pixels) { return std::max(1, qRound(pixels * factor())); }
} // namespace UiScale
