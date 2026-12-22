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

#ifndef UISCALE_H
#define UISCALE_H

#include <QFont>

namespace UiScale {
    inline constexpr int minimum_percent = 50;
    inline constexpr int maximum_percent = 300;
    inline constexpr int default_percent = 100;

    int clamp(int);
    int load();
    void save(int);
    int current();
    qreal factor();
    QFont baseFont();
    void apply(int);
    int scaledPixels(int);
} // namespace UiScale

#endif // UISCALE_H
