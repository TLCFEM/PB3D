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

#ifndef THEME_H
#define THEME_H

#include <QString>

// A compact, light theme that keeps the interface readable while giving
// the controls a modern, consistent look.
inline QString pb3dStyleSheet() {
    return QStringLiteral(R"(
QMainWindow {
    background: #eef2f7;
}
QDialog, QMessageBox {
    background: #f5f7fa;
}
QWidget {
    color: #1f2937;
}
QLabel {
    color: #334155;
    background: transparent;
}
QMenuBar {
    background: #ffffff;
    border-bottom: 1px solid #dbe3ec;
    padding: 2px 4px;
}
QMenuBar::item {
    background: transparent;
    padding: 5px 10px;
    border-radius: 5px;
}
QMenuBar::item:selected {
    background: #e8f0fe;
    color: #1d4ed8;
}
QMenu {
    background: #ffffff;
    border: 1px solid #d5deea;
    border-radius: 6px;
    padding: 4px;
}
QMenu::item {
    padding: 6px 24px 6px 10px;
    border-radius: 4px;
}
QMenu::item:selected {
    background: #eff6ff;
    color: #1d4ed8;
}
QMenu::separator {
    height: 1px;
    background: #e5eaf1;
    margin: 4px 6px;
}
QTabWidget#tab_main::pane {
    background: #ffffff;
    border: 1px solid #d8e0ea;
    border-radius: 10px;
    top: -1px;
}
QTabBar::tab {
    background: #e3eaf3;
    color: #475569;
    padding: 8px 14px;
    margin-right: 4px;
    margin-bottom: 4px;
    border-top-left-radius: 8px;
    border-top-right-radius: 8px;
    min-width: 58px;
}
QTabBar::tab:hover {
    background: #d6e4f7;
    color: #1e40af;
}
QTabBar::tab:selected {
    background: #2563eb;
    color: #ffffff;
    font-weight: 600;
}
QGroupBox {
    background: #fbfcfe;
    border: 1px solid #dce4ee;
    border-radius: 8px;
    margin-top: 11px;
    padding: 13px 9px 9px 9px;
}
QGroupBox::title {
    subcontrol-origin: margin;
    subcontrol-position: top left;
    left: 10px;
    padding: 0 5px;
    color: #1e3a8a;
    font-weight: 600;
}
QLineEdit, QSpinBox, QDoubleSpinBox, QComboBox {
    background: #ffffff;
    border: 1px solid #cbd5e1;
    border-radius: 6px;
    padding: 4px 6px;
    min-height: 21px;
    selection-background-color: #2563eb;
    selection-color: #ffffff;
}
QSpinBox, QDoubleSpinBox {
    padding-right: 22px;
}
QComboBox {
    padding-right: 24px;
}
QLineEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus {
    border: 1px solid #2563eb;
    background: #f8fbff;
}
QLineEdit:disabled, QSpinBox:disabled, QDoubleSpinBox:disabled, QComboBox:disabled {
    background: #eef2f7;
    color: #94a3b8;
    border-color: #dbe3ec;
}
QSpinBox::up-button, QDoubleSpinBox::up-button {
    subcontrol-origin: border;
    subcontrol-position: top right;
    width: 20px;
    margin: 1px 1px 0 0;
    border: none;
    border-left: 1px solid #e2e8f0;
    border-top-right-radius: 5px;
    background: #f8fafc;
}
QSpinBox::down-button, QDoubleSpinBox::down-button {
    subcontrol-origin: border;
    subcontrol-position: bottom right;
    width: 20px;
    margin: 0 1px 1px 0;
    border: none;
    border-left: 1px solid #e2e8f0;
    border-bottom-right-radius: 5px;
    background: #f8fafc;
}
QSpinBox::up-button:hover, QDoubleSpinBox::up-button:hover,
QSpinBox::down-button:hover, QDoubleSpinBox::down-button:hover {
    background: #e0edff;
}
QSpinBox::up-button:pressed, QDoubleSpinBox::up-button:pressed,
QSpinBox::down-button:pressed, QDoubleSpinBox::down-button:pressed {
    background: #c7defc;
}
QSpinBox::up-arrow, QDoubleSpinBox::up-arrow {
    image: url(:/arrow-up.svg);
    width: 10px;
    height: 10px;
}
QSpinBox::down-arrow, QDoubleSpinBox::down-arrow {
    image: url(:/arrow-down.svg);
    width: 10px;
    height: 10px;
}
QComboBox::drop-down {
    subcontrol-origin: border;
    subcontrol-position: top right;
    width: 22px;
    border: none;
}
QComboBox::down-arrow {
    image: url(:/arrow-down.svg);
    width: 12px;
    height: 12px;
}
QComboBox QAbstractItemView {
    background: #ffffff;
    border: 1px solid #cbd5e1;
    border-radius: 4px;
    selection-background-color: #dbeafe;
    selection-color: #1e3a8a;
    outline: 0;
}
QPushButton {
    background: #ffffff;
    border: 1px solid #cbd5e1;
    border-radius: 6px;
    padding: 6px 11px;
    min-height: 21px;
    color: #334155;
    font-weight: 500;
}
QPushButton:hover {
    background: #eff6ff;
    border-color: #60a5fa;
    color: #1d4ed8;
}
QPushButton:pressed {
    background: #dbeafe;
    border-color: #2563eb;
}
QPushButton:disabled {
    background: #f1f5f9;
    color: #94a3b8;
    border-color: #e2e8f0;
}
QPushButton:default,
QPushButton#button_add_node,
QPushButton#button_add_frame_section,
QPushButton#button_add_wall_section,
QPushButton#button_add_element,
QPushButton#button_add_bc,
QPushButton#button_add_load,
QPushButton#button_run {
    background: #2563eb;
    border-color: #2563eb;
    color: #ffffff;
    font-weight: 600;
}
QPushButton:default:hover,
QPushButton#button_add_node:hover,
QPushButton#button_add_frame_section:hover,
QPushButton#button_add_wall_section:hover,
QPushButton#button_add_element:hover,
QPushButton#button_add_bc:hover,
QPushButton#button_add_load:hover,
QPushButton#button_run:hover {
    background: #1d4ed8;
    border-color: #1d4ed8;
    color: #ffffff;
}
QPushButton:default:pressed,
QPushButton#button_add_node:pressed,
QPushButton#button_add_frame_section:pressed,
QPushButton#button_add_wall_section:pressed,
QPushButton#button_add_element:pressed,
QPushButton#button_add_bc:pressed,
QPushButton#button_add_load:pressed,
QPushButton#button_run:pressed {
    background: #1e40af;
    border-color: #1e40af;
}
QPushButton:disabled, QPushButton#button_run:disabled {
    background: #e8eef6;
    border-color: #dbe3ec;
    color: #94a3b8;
}
QPushButton#button_remove_element,
QPushButton#button_remove_all_element,
QPushButton#button_remove_frame_section,
QPushButton#button_remove_wall_section,
QPushButton#button_clear_bc,
QPushButton#button_clear_load,
QPushButton#reset_model {
    color: #b42318;
    border-color: #f0c9c5;
    background: #fff7f6;
}
QPushButton#button_remove_element:hover,
QPushButton#button_remove_all_element:hover,
QPushButton#button_remove_frame_section:hover,
QPushButton#button_remove_wall_section:hover,
QPushButton#button_clear_bc:hover,
QPushButton#button_clear_load:hover,
QPushButton#reset_model:hover {
    background: #feeceb;
    border-color: #e39a93;
    color: #912018;
}
QCheckBox {
    spacing: 6px;
    color: #334155;
}
QCheckBox:disabled {
    color: #94a3b8;
}
QSlider::groove:horizontal {
    height: 4px;
    background: #d9e2ec;
    border-radius: 2px;
}
QSlider::sub-page:horizontal {
    background: #93c5fd;
    border-radius: 2px;
}
QSlider::handle:horizontal {
    background: #2563eb;
    border: 2px solid #ffffff;
    width: 12px;
    margin: -6px 0;
    border-radius: 8px;
}
QSlider::handle:horizontal:hover {
    background: #1d4ed8;
}
QSplitter::handle:horizontal {
    background: transparent;
    width: 7px;
}
QSplitter::handle:horizontal:hover {
    background: #c7d6ea;
    border-radius: 3px;
}
QLabel#label_section_info, QLabel#label_section_info_2 {
    background: #f8fafc;
    border: 1px solid #e2e8f0;
    border-radius: 6px;
    padding: 7px 9px;
    color: #0f172a;
    font-family: monospace;
}
QToolTip {
    background: #1e293b;
    color: #f8fafc;
    border: none;
    padding: 4px 6px;
}
)");
}

#endif // THEME_H
