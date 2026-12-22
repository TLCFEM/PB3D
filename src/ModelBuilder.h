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

#ifndef MODELBUILDER_H
#define MODELBUILDER_H

#include <Database.h>
#include <QElapsedTimer>
#include <QMainWindow>
#include <QProcess>
#include <QStringList>
#include <QTimer>
#include <QVector>

QT_BEGIN_NAMESPACE

namespace Ui {
    class ModelBuilder;
}

QT_END_NAMESPACE

class QCloseEvent;

class ModelBuilder final : public QMainWindow {
    Q_OBJECT
public:
    explicit ModelBuilder(QWidget* = nullptr);
    ~ModelBuilder() override;

protected:
    void closeEvent(QCloseEvent*) override;

public slots:
    void highlightNode(const QString&, int);
    void highlightNodeA(const QString&);
    void highlightNodeB(const QString&);
    void highlightNodeC(const QString&);
    void highlightNodeD(const QString&);
    void highlightNodeE();

    void highlightElement(const QString&, int);
    void highlightElementA(const QString&);

    void showAbout();
    void openFile();
    void writeOutput();
    void saveScreenshot();
    void undoLastDeletion();

private slots:
    void on_box_element_currentTextChanged(const QString&);
    void on_box_element_type_currentTextChanged(const QString&);
    void on_box_frame_section_textHighlighted(const QString&);
    void on_box_load_type_currentTextChanged(const QString&);
    void on_box_modify_type_currentIndexChanged(int);
    void on_box_section_2_textHighlighted(const QString&);
    void on_box_section_textHighlighted(const QString&);
    void on_box_unit_currentIndexChanged(int);
    void on_box_wall_section_textHighlighted(const QString&);
    void on_button_add_bc_clicked();
    void on_button_add_element_clicked();
    void on_button_add_frame_section_clicked();
    void on_button_add_load_clicked();
    void on_button_add_node_clicked();
    void on_button_add_wall_section_clicked();
    void on_button_change_section_clicked();
    void on_button_clear_bc_clicked();
    void on_button_clear_load_clicked();
    void on_button_modify_node_clicked();
    void on_button_remove_all_element_clicked();
    void on_button_remove_element_clicked();
    void on_button_remove_frame_section_clicked();
    void on_button_remove_wall_section_clicked();
    void on_button_split_element_clicked();
    void on_input_absf_textChanged(const QString&);
    void on_input_absu_textChanged(const QString&);
    void on_input_absx_textChanged(const QString&);
    void on_input_damping_textChanged(const QString&);
    void on_input_frame_section_tag_textChanged(const QString&);
    void on_input_period_textChanged(const QString&);
    void on_input_qfx_textChanged(const QString&);
    void on_input_qfy_textChanged(const QString&);
    void on_input_qfz_textChanged(const QString&);
    void on_input_qwx_textChanged(const QString&);
    void on_input_qwy_textChanged(const QString&);
    void on_input_relf_textChanged(const QString&);
    void on_input_relu_textChanged(const QString&);
    void on_input_relx_textChanged(const QString&);
    void on_input_scale_textChanged(const QString&);
    void on_input_ui_scale_valueChanged(int);
    void on_input_wall_section_tag_textChanged(const QString&);
    void on_reset_model_clicked();
    void on_box_element_textHighlighted(const QString&);
    void on_check_accx_clicked(bool);
    void on_check_accy_clicked(bool);
    void on_button_select_clicked();
    void on_button_run_clicked();
    void onSolverOutputReady();
    void onSolverFinished(int, QProcess::ExitStatus);
    void onSolverError(QProcess::ProcessError);
    void updateSolverElapsed();
    void onCanvasModelChanged();
    void onCanvasModelAboutToDelete();
    void onCanvasNodeClicked(int);
    void onCanvasElementClicked(int);
    void onCanvasSelectionCleared();

private:
    Ui::ModelBuilder* ui;
    Database model;

    QVector<Database> undo_stack;

    QVector<int> highlighted_node = QVector<int>(4, 0);
    QVector<int> highlighted_group = QVector<int>();
    QVector<int> highlighted_element = QVector<int>(1, 0);

    void updateNodeList() const;
    void updateFrameSectionList();
    void updateWallSectionList();
    void updateElementList() const;

    void updateAnalysisSetting() const;
    void refreshModelView();
    void resetHighlightState();
    void resetSolverStatus();
    void finishSolver(int, QProcess::ExitStatus);
    void failSolver(const QString&, const QString&);
    QStringList solverResultFiles(const QString&, qint64) const;
    void updateWindowTitle();
    void markDirty();
    bool maybeSaveChanges();
    void applyUiScaleConstraints();

    void saveUndoState();
    void finishDeletion();
    void updateUndoAction() const;

    QProcess solver_process;
    QTimer solver_timer;
    QElapsedTimer solver_elapsed;
    QString solver_output;
    QString solver_result_directory;
    qint64 solver_start_ms = 0;

    QString saved_file_name;
    bool saved = true;
};
#endif // MODELBUILDER_H
