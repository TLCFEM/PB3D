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

#include "ModelBuilder.h"

#include "ModelRenderer.h"
#include "UiScale.h"
#include "ui_ModelBuilder.h"

#include <QCloseEvent>
#include <QCoreApplication>
#include <QDateTime>
#include <QDir>
#include <QFileDialog>
#include <QFileInfo>
#include <QMessageBox>
#include <QSignalBlocker>
#include <QStringList>
#include <QSvgRenderer>
#include <QSvgWidget>
#include <array>
#include <cmath>
#include <limits>

namespace {
    bool read_double(const QLineEdit* edit, double& value) {
        auto ok = false;
        const auto parsed = edit->text().trimmed().toDouble(&ok);
        if(!ok || !std::isfinite(parsed)) return false;
        value = parsed;
        return true;
    }

    bool read_int(const QLineEdit* edit, int& value) {
        auto ok = false;
        const auto parsed = edit->text().trimmed().toInt(&ok);
        if(!ok) return false;
        value = parsed;
        return true;
    }

    void warn(QWidget* parent, const QString& text) { QMessageBox::warning(parent, QObject::tr("Invalid input"), text); }

    QString format_elapsed(const qint64 milliseconds) {
        const auto seconds = milliseconds / 1000;
        if(seconds < 60) return QStringLiteral("%1.%2 s").arg(seconds).arg((milliseconds % 1000) / 100);
        return QStringLiteral("%1 min %2 s").arg(seconds / 60).arg(seconds % 60);
    }

    QString last_output_line(const QString& output) {
        const auto lines = output.split(QLatin1Char('\n'));
        for(auto it = lines.crbegin(); it != lines.crend(); ++it) {
            const auto line = it->trimmed();
            if(line.isEmpty()) continue;
            return line.size() > 240 ? line.left(237) + QStringLiteral("...") : line;
        }
        return {};
    }
} // namespace

ModelBuilder::ModelBuilder(QWidget* parent)
    : QMainWindow(parent)
    , ui(new Ui::ModelBuilder) {
    ui->setupUi(this);

    const auto ui_scale = UiScale::load();
    if(UiScale::current() != ui_scale) UiScale::apply(ui_scale);
    {
        const QSignalBlocker blocker(ui->input_ui_scale);
        ui->input_ui_scale->setValue(ui_scale);
    }
    ui->canvas->setUiScale(ui_scale);
    applyUiScaleConstraints();

    ui->canvas->setModel(&model);

    connect(ui->canvas, &ModelRenderer::modelChanged, this, &ModelBuilder::onCanvasModelChanged);
    connect(ui->canvas, &ModelRenderer::modelAboutToDelete, this, &ModelBuilder::onCanvasModelAboutToDelete);
    connect(ui->canvas, &ModelRenderer::nodeClicked, this, &ModelBuilder::onCanvasNodeClicked);
    connect(ui->canvas, &ModelRenderer::elementClicked, this, &ModelBuilder::onCanvasElementClicked);
    connect(ui->canvas, &ModelRenderer::selectionCleared, this, &ModelBuilder::onCanvasSelectionCleared);

    connect(&solver_process, &QProcess::readyReadStandardOutput, this, &ModelBuilder::onSolverOutputReady);
    connect(&solver_process, QOverload<int, QProcess::ExitStatus>::of(&QProcess::finished), this, &ModelBuilder::onSolverFinished);
    connect(&solver_process, &QProcess::errorOccurred, this, &ModelBuilder::onSolverError);
    connect(&solver_timer, &QTimer::timeout, this, &ModelBuilder::updateSolverElapsed);
    solver_process.setProcessChannelMode(QProcess::MergedChannels);
    solver_timer.setInterval(100);
    ui->label_solver_status->setStyleSheet(QStringLiteral("font-weight: 600;"));
    resetSolverStatus();

    updateAnalysisSetting();
    refreshModelView();
    updateUndoAction();
    updateWindowTitle();
}

void ModelBuilder::closeEvent(QCloseEvent* event) {
    if(!maybeSaveChanges()) {
        event->ignore();
        return;
    }

    if(solver_process.state() != QProcess::NotRunning) {
        const auto choice = QMessageBox::question(this, tr("Solver running"), tr("The solver is still running. Stop it and close PB3D?"), QMessageBox::Yes | QMessageBox::No, QMessageBox::No);
        if(choice != QMessageBox::Yes) {
            event->ignore();
            return;
        }
        solver_timer.stop();
        solver_process.terminate();
        if(!solver_process.waitForFinished(2000)) {
            solver_process.kill();
            solver_process.waitForFinished(2000);
        }
    }

    event->accept();
}

bool ModelBuilder::maybeSaveChanges() {
    if(saved) return true;

    const auto choice = QMessageBox::warning(this, tr("Unsaved changes"), tr("The model has unsaved changes. Save before continuing?"), QMessageBox::Save | QMessageBox::Discard | QMessageBox::Cancel, QMessageBox::Save);

    if(choice == QMessageBox::Cancel) return false;
    if(choice == QMessageBox::Discard) return true;

    writeOutput();
    return saved;
}

void ModelBuilder::updateWindowTitle() {
    const auto name = saved_file_name.isEmpty() ? tr("Untitled") : QFileInfo(saved_file_name).fileName();
    setWindowTitle(tr("%1%2 - PB3D").arg(name, saved ? QString() : QStringLiteral("*")));
}

void ModelBuilder::markDirty() {
    saved = false;
    updateWindowTitle();
}

void ModelBuilder::applyUiScaleConstraints() {
    // The side panel has a fixed maximum width in the designer file. Let it
    // grow with the interface scale so larger fonts are not clipped.
    const auto panel_width = std::max(700, qRound(700 * UiScale::factor()));
    ui->tab_main->setMaximumWidth(panel_width);
}

void ModelBuilder::refreshModelView() {
    updateNodeList();
    updateFrameSectionList();
    updateWallSectionList();
    updateElementList();

    ui->input_node_tag->setValue(model.getNextNodeTag());
    ui->input_element_tag->setValue(model.getNextElementTag());

    updateAnalysisSetting();

    ui->canvas->repaint();
}

void ModelBuilder::resetHighlightState() {
    for(const auto tag : highlighted_node) model.highlight<Database::Node>(tag, false);
    for(const auto tag : highlighted_element) model.highlight<Database::Element>(tag, false);
    for(const auto tag : highlighted_group) model.highlight<Database::Node>(tag, false);

    highlighted_node.fill(0);
    highlighted_element.fill(0);
    highlighted_group.clear();

    const std::array<QComboBox*, 5> combos{ui->box_node, ui->box_node_i, ui->box_node_j, ui->box_node_load, ui->box_element};
    for(auto* combo : combos) {
        const QSignalBlocker blocker(combo);
        combo->setCurrentIndex(0);
    }

    ui->label_section_info->clear();
    ui->label_section_info_2->clear();
}

void ModelBuilder::onCanvasModelChanged() {
    resetHighlightState();

    updateNodeList();
    updateElementList();

    finishDeletion();

    saved = false;
    updateWindowTitle();
}

void ModelBuilder::onCanvasModelAboutToDelete() { saveUndoState(); }

void ModelBuilder::onCanvasNodeClicked(const int tag) {
    const auto it = model.getNodePool().find(tag);
    if(it == model.getNodePool().end()) return;

    const auto was_highlighted = it->second.highlighted;
    resetHighlightState();

    if(!was_highlighted) {
        const auto text = QString::number(tag);
        {
            const QSignalBlocker blocker(ui->box_node);
            const auto index = ui->box_node->findText(text);
            if(index >= 0) ui->box_node->setCurrentIndex(index);
        }
        highlightNodeA(text);
    }

    ui->canvas->repaint();
}

void ModelBuilder::onCanvasElementClicked(const int tag) {
    const auto it = model.getElementPool().find(tag);
    if(it == model.getElementPool().end()) return;

    const auto was_highlighted = it->second.highlighted;
    resetHighlightState();

    if(!was_highlighted) {
        const auto text = QString::number(tag);
        {
            const QSignalBlocker blocker(ui->box_element);
            const auto index = ui->box_element->findText(text);
            if(index >= 0) ui->box_element->setCurrentIndex(index);
        }
        highlightElementA(text);
        on_box_element_currentTextChanged(text);
        on_box_element_textHighlighted(text);
    }

    ui->canvas->repaint();
}

void ModelBuilder::onCanvasSelectionCleared() {
    resetHighlightState();
    ui->canvas->repaint();
}

void ModelBuilder::resetSolverStatus() {
    if(solver_process.state() != QProcess::NotRunning) return;

    solver_timer.stop();
    solver_elapsed.invalidate();
    solver_output.clear();
    solver_result_directory.clear();
    solver_start_ms = 0;

    ui->label_solver_status->setText(tr("Ready to run"));
    ui->label_solver_elapsed->setText(tr("0.0 s"));
    ui->label_solver_results->setText(tr("No results yet"));
    ui->progress_solver->setRange(0, 1);
    ui->progress_solver->setValue(0);
    ui->button_run->setText(tr("Run"));
    ui->button_run->setEnabled(true);
    ui->button_select->setEnabled(true);
}

QStringList ModelBuilder::solverResultFiles(const QString& directory, const qint64 since_ms) const {
    QStringList files;
    const QStringList names{
        QStringLiteral("PB3D-PLOT.OUT"),
        QStringLiteral("PB3D-CHECK.OUT"),
        QStringLiteral("PB3D-WALLS.OUT"),
        QStringLiteral("PB3D-DSP.OUT"),
        QStringLiteral("PB3D-ACC.OUT"),
    };

    for(const auto& name : names) {
        const QFileInfo info(QDir(directory).filePath(name));
        if(!info.exists() || info.size() <= 0) continue;
        if(since_ms > 0 && info.lastModified().toMSecsSinceEpoch() < since_ms - 1000) continue;
        files.append(name);
    }

    return files;
}

void ModelBuilder::failSolver(const QString& status, const QString& detail) {
    solver_timer.stop();
    ui->label_solver_elapsed->setText(format_elapsed(solver_elapsed.isValid() ? solver_elapsed.elapsed() : 0));
    ui->progress_solver->setRange(0, 1);
    ui->progress_solver->setValue(0);
    ui->button_run->setText(tr("Run"));
    ui->button_run->setEnabled(true);
    ui->button_select->setEnabled(true);
    ui->label_solver_status->setText(status);
    ui->label_solver_results->setText(detail.isEmpty() ? tr("No results are ready.") : tr("No results are ready.\n%1").arg(detail));
}

void ModelBuilder::finishSolver(const int exit_code, const QProcess::ExitStatus exit_status) {
    solver_timer.stop();
    solver_output += QString::fromLocal8Bit(solver_process.readAllStandardOutput());
    solver_output += QString::fromLocal8Bit(solver_process.readAllStandardError());
    if(solver_output.size() > 32768) solver_output = solver_output.right(32768);

    ui->label_solver_elapsed->setText(format_elapsed(solver_elapsed.isValid() ? solver_elapsed.elapsed() : 0));
    ui->progress_solver->setRange(0, 1);
    ui->button_run->setText(tr("Run"));
    ui->button_run->setEnabled(true);
    ui->button_select->setEnabled(true);

    const auto stopped = solver_output.contains(QStringLiteral("PROGRAM STOPS")) || solver_output.contains(QStringLiteral("NO SOLUTION HAS BEEN ACHIEVED"));
    if(exit_status == QProcess::NormalExit && exit_code == 0 && !stopped) {
        const auto files = solverResultFiles(solver_result_directory, solver_start_ms);
        ui->progress_solver->setValue(1);
        if(files.isEmpty()) {
            ui->label_solver_status->setText(tr("Solver finished"));
            ui->label_solver_results->setText(tr("No result files were found in\n%1").arg(QDir::toNativeSeparators(solver_result_directory)));
        }
        else {
            ui->label_solver_status->setText(tr("Solver finished - results are ready"));
            ui->label_solver_results->setText(tr("%1\n%2").arg(files.join(QStringLiteral(", ")), QDir::toNativeSeparators(solver_result_directory)));
        }
        return;
    }

    ui->progress_solver->setValue(0);
    if(exit_status == QProcess::CrashExit)
        ui->label_solver_status->setText(tr("Solver failed - process crashed"));
    else if(exit_code != 0)
        ui->label_solver_status->setText(tr("Solver failed - exit code %1").arg(exit_code));
    else
        ui->label_solver_status->setText(tr("Solver stopped before completion"));

    const auto detail = last_output_line(solver_output);
    ui->label_solver_results->setText(detail.isEmpty() ? tr("No results are ready.") : tr("No results are ready.\n%1").arg(detail));
}

void ModelBuilder::onSolverOutputReady() {
    solver_output += QString::fromLocal8Bit(solver_process.readAllStandardOutput());
    solver_output += QString::fromLocal8Bit(solver_process.readAllStandardError());
    if(solver_output.size() > 65536) solver_output = solver_output.right(32768);
}

void ModelBuilder::onSolverFinished(const int exit_code, const QProcess::ExitStatus exit_status) { finishSolver(exit_code, exit_status); }

void ModelBuilder::onSolverError(const QProcess::ProcessError error) {
    if(error == QProcess::FailedToStart) failSolver(tr("Failed to start solver"), solver_process.errorString());
}

void ModelBuilder::updateSolverElapsed() { ui->label_solver_elapsed->setText(format_elapsed(solver_elapsed.elapsed())); }

void ModelBuilder::saveUndoState() { undo_stack.append(model); }

void ModelBuilder::finishDeletion() {
    if(!undo_stack.isEmpty() && model.getRevision() == undo_stack.last().getRevision()) undo_stack.removeLast();
    updateUndoAction();
}

void ModelBuilder::updateUndoAction() const { ui->actionUndo_last_deletion->setEnabled(!undo_stack.isEmpty()); }

ModelBuilder::~ModelBuilder() {
    if(solver_process.state() != QProcess::NotRunning) {
        solver_timer.stop();
        solver_process.kill();
        solver_process.waitForFinished(2000);
    }
    delete ui;
}

void ModelBuilder::highlightNode(const QString& text, const int index) {
    const auto tag = text.toInt();

    model.highlight<Database::Node>(highlighted_node.at(index), false);
    highlighted_node[index] = 0;

    if(highlighted_node.count(tag) == 0 || tag == 0) {
        model.highlight<Database::Node>(tag, true);
        highlighted_node[index] = tag;
    }

    ui->canvas->repaint();
}

void ModelBuilder::highlightNodeA(const QString& text) {
    highlightNode(text, 0);

    if(ui->box_modify_type->currentIndex() == 3 && text.toInt() != 0) {
        const auto it = model.getNodePool().find(text.toInt());
        if(it != model.getNodePool().end()) {
            const auto& coor = it->second.position;
            ui->input_modify_node_a->setText(QString::number(coor.x()));
            ui->input_modify_node_b->setText(QString::number(coor.y()));
            ui->input_modify_node_c->setText(QString::number(coor.z()));
        }
    }
}

void ModelBuilder::highlightNodeB(const QString& text) { highlightNode(text, 1); }

void ModelBuilder::highlightNodeC(const QString& text) { highlightNode(text, 2); }

void ModelBuilder::highlightNodeD(const QString& text) { highlightNode(text, 3); }

void ModelBuilder::highlightNodeE() {
    const auto index = ui->box_modify_type->currentIndex();

    const auto text_a = ui->input_modify_node_a->text();
    const auto text_b = ui->input_modify_node_b->text();
    const auto text_c = ui->input_modify_node_c->text();

    for(const auto& I : highlighted_group) model.highlight<Database::Node>(I, false);

    highlighted_group.clear();

    if(1 == index) {
        auto a = text_a.toInt();
        auto b = text_b.toInt();
        auto c = text_c.toInt();
        if(b < 0) b = -b;
        if(c == 0) c = a;
        if(a == 0) a = c;
        if(c <= a) std::swap(a, c);
        if(b == 0) b = std::max(c - a, 1);
        const auto count = (static_cast<long long>(c) - a) / b + 1;
        if(count <= 0 || count > 100000) {
            ui->canvas->repaint();
            return;
        }
        while(a <= c) {
            model.highlight<Database::Node>(a, true);
            highlighted_group.append(a);
            a += b;
        }
    }
    else if(2 == index) {
        if(text_a.size() + text_b.size() + text_c.size() == 0) return;

        const auto& node_pool = model.getNodePool();

        auto I = node_pool.begin();
        while(I != node_pool.end()) {
            const auto flag_x = text_a.size() == 0 || std::fabs(text_a.toFloat() - I->second.position.x()) < 1E-8;
            const auto flag_y = text_b.size() == 0 || std::fabs(text_b.toFloat() - I->second.position.y()) < 1E-8;
            const auto flag_z = text_c.size() == 0 || std::fabs(text_c.toFloat() - I->second.position.z()) < 1E-8;

            if(flag_x && flag_y && flag_z) {
                model.highlight<Database::Node>(I->first, true);
                highlighted_group.append(I->first);
            }

            ++I;
        }
    }

    ui->canvas->repaint();
}

void ModelBuilder::highlightElement(const QString& text, const int index) {
    const auto tag = text.toInt();

    model.highlight<Database::Element>(highlighted_element.at(index), false);
    highlighted_element[index] = 0;

    if(highlighted_element.count(tag) == 0 || tag == 0) {
        model.highlight<Database::Element>(tag, true);
        highlighted_element[index] = tag;
    }

    ui->canvas->repaint();
}

void ModelBuilder::highlightElementA(const QString& text) { highlightElement(text, 0); }

void ModelBuilder::writeOutput() {
    QFileDialog dialog(this);
    dialog.setFileMode(QFileDialog::AnyFile);
    dialog.setAcceptMode(QFileDialog::AcceptSave);
    dialog.setNameFilter(tr("PB3D model (*.IN *.in);;All files (*)"));
    dialog.setDefaultSuffix(QStringLiteral("IN"));
    if(!saved_file_name.isEmpty()) dialog.selectFile(saved_file_name);

    if(!dialog.exec()) return;

    const auto filename = dialog.selectedFiles();
    if(filename.size() != 1) return;

    auto path = filename.at(0);
    if(QFileInfo(path).suffix().isEmpty()) path += QStringLiteral(".IN");

    if(!model.saveModel(path)) {
        QMessageBox::critical(this, tr("Error"), tr("Failed to save the model to\n%1").arg(path));
        return;
    }

    saved_file_name = path;
    saved = true;
    updateWindowTitle();
    resetSolverStatus();
    ui->canvas->repaint();
}

void ModelBuilder::saveScreenshot() {
    QFileDialog dialog(this);
    dialog.setFileMode(QFileDialog::AnyFile);
    dialog.setAcceptMode(QFileDialog::AcceptSave);
    dialog.setNameFilter(tr("PNG image (*.png);;All files (*)"));
    dialog.setDefaultSuffix(QStringLiteral("png"));

    if(!dialog.exec()) return;

    const auto filename = dialog.selectedFiles();
    if(filename.size() != 1) return;

    auto path = filename.at(0);
    if(QFileInfo(path).suffix().compare(QStringLiteral("png"), Qt::CaseInsensitive) != 0) path += QStringLiteral(".png");

    if(!ui->canvas->grabFramebuffer().save(path, "PNG")) QMessageBox::critical(this, tr("Error"), tr("Failed to save the screenshot to\n%1").arg(path));
}

void ModelBuilder::undoLastDeletion() {
    if(undo_stack.isEmpty()) return;

    auto snapshot = undo_stack.takeLast();
    model.replaceWith(std::move(snapshot));

    // Snapshots can carry the highlight flag of an object that was selected
    // when it was deleted. Restored objects should use their normal colour.
    for(const auto tag : model.getNodeTag()) model.highlight<Database::Node>(tag, false);
    for(const auto tag : model.getElementTag()) model.highlight<Database::Element>(tag, false);

    resetHighlightState();
    refreshModelView();

    saved = false;
    updateUndoAction();
    updateWindowTitle();
}

void ModelBuilder::showAbout() {
    QDialog about(this);

    about.setLayout(new QHBoxLayout(&about));
    about.layout()->setSpacing(30);

    QSvgWidget uc_logo(":res/UCBLACK.svg");
    uc_logo.renderer()->setAspectRatioMode(Qt::KeepAspectRatio);
    about.layout()->addWidget(&uc_logo);

    QLabel label(&about);

    const auto license =
        "Copyright (C) 2021 Theodore Chang, Minghao Li\n\n"
        "This program is free software: you can redistribute it and/or modify\n"
        "it under the terms of the GNU General Public License as published by\n"
        "the Free Software Foundation, either version 3 of the License, or\n"
        "(at your option) any later version.\n\n"
        "This program is distributed in the hope that it will be useful,\n"
        "but WITHOUT ANY WARRANTY; without even the implied warranty of\n"
        "MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the\n"
        "GNU General Public License for more details.\n\n"
        "You should have received a copy of the GNU General Public License\n"
        "along with this program. If not, see <http://www.gnu.org/licenses/>.\n\n"
        "PB3D is a simple application to visualise frame models\n"
        "and generate model input files for finite element analysis.\n\n"
        "The program is written and compiled with " +
        tr("Qt version %1.\n").arg(qVersion()) +
        "The program is licensed under GNU GPLv3.\n"
        "The source code can be acquired via GitHub repository.\n\n"
        "The software is written and maintained by\n"
        "\tDr. Minghao Li\t\tminghao.li@canterbury.ac.nz\n"
        "\tDr. Theodore Chang\t\ttlcfem@gmail.com";

    label.setText(license);

    auto font = label.font();
    font.setPixelSize(UiScale::scaledPixels(13));
    label.setFont(font);

    about.layout()->addWidget(&label);

    about.adjustSize();
    about.setFixedSize(about.size());
    about.exec();
}

void ModelBuilder::openFile() {
    if(!maybeSaveChanges()) return;

    QFileDialog dialog(this);
    dialog.setFileMode(QFileDialog::ExistingFile);
    dialog.setNameFilter(tr("PB3D model (*.IN *.in);;All files (*)"));

    if(!dialog.exec()) return;

    const auto filename = dialog.selectedFiles();
    if(filename.size() != 1) return;

    // loadModel() is transactional, so a failed read leaves the current model intact.
    if(!model.loadModel(filename.at(0))) {
        QMessageBox::critical(this, tr("Error"), tr("Failed to read the model file\n%1\n\nPlease make sure the input file is correct.").arg(filename.at(0)));
        return;
    }

    saved_file_name = filename.at(0);
    saved = true;

    undo_stack.clear();
    resetHighlightState();
    refreshModelView();

    ui->canvas->resetView();
    updateUndoAction();
    updateWindowTitle();
    resetSolverStatus();
}

void ModelBuilder::updateNodeList() const {
    ui->box_node->clear();
    ui->box_node_i->clear();
    ui->box_node_j->clear();
    ui->box_node_load->clear();
    ui->box_node->addItem("");
    ui->box_node_i->addItem("");
    ui->box_node_j->addItem("");
    ui->box_node_load->addItem("");
    for(const auto& I : model.getNodeTag()) {
        ui->box_node->addItem(QString::number(I));
        ui->box_node_i->addItem(QString::number(I));
        ui->box_node_j->addItem(QString::number(I));
        ui->box_node_load->addItem(QString::number(I));
    }

    ui->canvas->repaint();
}

void ModelBuilder::updateElementList() const {
    ui->box_element->clear();
    ui->box_element->addItem("");

    for(const auto& I : model.getElementTag()) ui->box_element->addItem(QString::number(I));

    ui->canvas->repaint();
}

void ModelBuilder::updateAnalysisSetting() const {
    // Reflect the model without echoing changes back into it or dirtying it.
    const QSignalBlocker unit_blocker(ui->box_unit);
    const QSignalBlocker damping_blocker(ui->input_damping);
    const QSignalBlocker period_blocker(ui->input_period);
    const QSignalBlocker scale_blocker(ui->input_scale);
    const QSignalBlocker qfx_blocker(ui->input_qfx);
    const QSignalBlocker qfy_blocker(ui->input_qfy);
    const QSignalBlocker qfz_blocker(ui->input_qfz);
    const QSignalBlocker qwx_blocker(ui->input_qwx);
    const QSignalBlocker qwy_blocker(ui->input_qwy);
    const QSignalBlocker accx_blocker(ui->check_accx);
    const QSignalBlocker accy_blocker(ui->check_accy);
    const QSignalBlocker accx_text_blocker(ui->input_accx);
    const QSignalBlocker accy_text_blocker(ui->input_accy);
    const QSignalBlocker relf_blocker(ui->input_relf);
    const QSignalBlocker relx_blocker(ui->input_relx);
    const QSignalBlocker relu_blocker(ui->input_relu);
    const QSignalBlocker absf_blocker(ui->input_absf);
    const QSignalBlocker absx_blocker(ui->input_absx);
    const QSignalBlocker absu_blocker(ui->input_absu);

    ui->box_unit->setCurrentIndex(qBound(0, model.unit_system - 1, ui->box_unit->count() - 1));

    ui->input_damping->setText(QString::number(model.damping_ratio));
    ui->input_period->setText(QString::number(model.natural_period));
    ui->input_scale->setText(QString::number(model.scale_factor));

    ui->input_qfx->setValue(model.quadrature_frame.value(0, 5));
    ui->input_qfy->setValue(model.quadrature_frame.value(1, 5));
    ui->input_qfz->setValue(model.quadrature_frame.value(2, 5));
    ui->input_qwx->setValue(model.quadrature_wall.value(0, 5));
    ui->input_qwy->setValue(model.quadrature_wall.value(1, 9));

    const auto has_accx = !model.acc_record.value(0).isEmpty();
    const auto has_accy = !model.acc_record.value(1).isEmpty();

    ui->check_accx->setChecked(has_accx);
    ui->input_accx->setEnabled(has_accx);
    ui->input_accx->setText(model.acc_record.value(0));

    ui->check_accy->setChecked(has_accy);
    ui->input_accy->setEnabled(has_accy);
    ui->input_accy->setText(model.acc_record.value(1));

    ui->input_relf->setText(QString::number(model.tolerance.value(0)));
    ui->input_relx->setText(QString::number(model.tolerance.value(1)));
    ui->input_relu->setText(QString::number(model.tolerance.value(2)));
    ui->input_absf->setText(QString::number(model.tolerance.value(3)));
    ui->input_absx->setText(QString::number(model.tolerance.value(4)));
    ui->input_absu->setText(QString::number(model.tolerance.value(5)));
}

void ModelBuilder::updateWallSectionList() {
    ui->input_wall_section_tag->setValue(model.getNextWallSectionTag());

    ui->box_wall_section->clear();
    for(const auto& I : model.getWallSectionTag()) { ui->box_wall_section->addItem(QString::number(I)); }

    if(ui->box_element_type->currentText() == "Wall") {
        ui->box_section->clear();
        for(const auto& I : model.getWallSectionTag()) { ui->box_section->addItem(QString::number(I)); }
    }

    ui->canvas->repaint();
}

void ModelBuilder::updateFrameSectionList() {
    ui->input_frame_section_tag->setValue(model.getNextFrameSectionTag());

    ui->box_frame_section->clear();
    for(const auto& I : model.getFrameSectionTag()) { ui->box_frame_section->addItem(QString::number(I)); }

    if(ui->box_element_type->currentText() != "Wall") {
        ui->box_section->clear();
        for(const auto& I : model.getFrameSectionTag()) { ui->box_section->addItem(QString::number(I)); }
    }

    ui->canvas->repaint();
}

void ModelBuilder::on_box_unit_currentIndexChanged(const int index) {
    if(model.changeUnit(index + 1)) {
        saved = false;
        updateWindowTitle();
    }
}

void ModelBuilder::on_input_scale_textChanged(const QString& F) {
    if(model.changeScale(F)) {
        saved = false;
        updateWindowTitle();
    }
}

void ModelBuilder::on_input_ui_scale_valueChanged(const int value) {
    UiScale::apply(value);
    UiScale::save(value);
    ui->canvas->setUiScale(value);
    applyUiScaleConstraints();
    ui->canvas->update();
}

void ModelBuilder::on_input_damping_textChanged(const QString& F) {
    if(model.changeDamping(F)) {
        saved = false;
        updateWindowTitle();
    }
}

void ModelBuilder::on_input_period_textChanged(const QString& F) {
    if(model.changePeriod(F)) {
        saved = false;
        updateWindowTitle();
    }
}

void ModelBuilder::on_input_qfx_textChanged(const QString&) {
    if(model.changeQuadratureFrame(0, ui->input_qfx->value())) {
        markDirty();
        return;
    }
    const QSignalBlocker blocker(ui->input_qfx);
    ui->input_qfx->setValue(model.quadrature_frame.value(0, 5));
}

void ModelBuilder::on_input_qfy_textChanged(const QString&) {
    if(model.changeQuadratureFrame(1, ui->input_qfy->value())) {
        markDirty();
        return;
    }
    const QSignalBlocker blocker(ui->input_qfy);
    ui->input_qfy->setValue(model.quadrature_frame.value(1, 5));
}

void ModelBuilder::on_input_qfz_textChanged(const QString&) {
    if(model.changeQuadratureFrame(2, ui->input_qfz->value())) {
        markDirty();
        return;
    }
    const QSignalBlocker blocker(ui->input_qfz);
    ui->input_qfz->setValue(model.quadrature_frame.value(2, 5));
}

void ModelBuilder::on_input_qwx_textChanged(const QString&) {
    if(model.changeQuadratureWall(0, ui->input_qwx->value())) {
        markDirty();
        return;
    }
    const QSignalBlocker blocker(ui->input_qwx);
    ui->input_qwx->setValue(model.quadrature_wall.value(0, 5));
}

void ModelBuilder::on_input_qwy_textChanged(const QString&) {
    if(model.changeQuadratureWall(1, ui->input_qwy->value())) {
        markDirty();
        return;
    }
    const QSignalBlocker blocker(ui->input_qwy);
    ui->input_qwy->setValue(model.quadrature_wall.value(1, 9));
}

void ModelBuilder::on_box_modify_type_currentIndexChanged(const int type) {
    ui->box_node->setCurrentIndex(0);
    ui->input_modify_node_a->setText("");
    ui->input_modify_node_b->setText("");
    ui->input_modify_node_c->setText("");
    if(0 == type) {
        ui->label_modify_node_a->setText("");
        ui->label_modify_node_b->setText("");
        ui->label_modify_node_c->setText("");
        ui->label_modify_node_a->setDisabled(true);
        ui->label_modify_node_b->setDisabled(true);
        ui->label_modify_node_c->setDisabled(true);
        ui->input_modify_node_a->setDisabled(true);
        ui->input_modify_node_b->setDisabled(true);
        ui->input_modify_node_c->setDisabled(true);
        ui->label_valid_node->setDisabled(false);
        ui->box_node->setDisabled(false);
    }
    else {
        ui->label_modify_node_a->setDisabled(false);
        ui->label_modify_node_b->setDisabled(false);
        ui->label_modify_node_c->setDisabled(false);
        ui->input_modify_node_a->setDisabled(false);
        ui->input_modify_node_b->setDisabled(false);
        ui->input_modify_node_c->setDisabled(false);
        if(1 == type) {
            ui->label_modify_node_a->setText("Start");
            ui->label_modify_node_b->setText("Interval");
            ui->label_modify_node_c->setText("End");
            ui->label_valid_node->setDisabled(true);
            ui->box_node->setDisabled(true);
        }
        else if(2 == type) {
            ui->label_modify_node_a->setText("A");
            ui->label_modify_node_b->setText("B");
            ui->label_modify_node_c->setText("C");
            ui->label_valid_node->setDisabled(true);
            ui->box_node->setDisabled(true);
        }
        else if(3 == type) {
            ui->label_modify_node_a->setText("New X");
            ui->label_modify_node_b->setText("New Y");
            ui->label_modify_node_c->setText("New Z");
            ui->label_valid_node->setDisabled(false);
            ui->box_node->setDisabled(false);
        }
    }
}

void ModelBuilder::on_button_split_element_clicked() {
    const auto tag = ui->box_element->currentText().toInt();
    const auto segment = ui->input_split->value();

    if(tag <= 0) return;
    if(segment < 2) {
        warn(this, tr("Please enter a valid number of segments (at least two)."));
        return;
    }

    if(!model.splitElement(tag, segment)) {
        warn(this, tr("Unable to split element %1.").arg(tag));
        return;
    }

    ui->input_node_tag->setValue(model.getNextNodeTag());
    updateNodeList();

    ui->input_element_tag->setValue(model.getNextElementTag());
    updateElementList();

    markDirty();
}

void ModelBuilder::on_button_remove_wall_section_clicked() {
    const auto tag = ui->box_wall_section->currentText().toInt();
    if(tag == 0 || model.getWallSectionPool().count(tag) == 0) return;

    saveUndoState();
    if(model.removeWallSection(tag)) {
        finishDeletion();
        updateWallSectionList();
        updateElementList();
        ui->input_element_tag->setValue(model.getNextElementTag());
        markDirty();
    }
}

void ModelBuilder::on_button_remove_frame_section_clicked() {
    const auto tag = ui->box_frame_section->currentText().toInt();
    if(tag == 0 || model.getFrameSectionPool().count(tag) == 0) return;

    saveUndoState();
    if(model.removeFrameSection(tag)) {
        finishDeletion();
        updateFrameSectionList();
        updateElementList();
        ui->input_element_tag->setValue(model.getNextElementTag());
        markDirty();
    }
}

void ModelBuilder::on_button_remove_element_clicked() {
    const auto tag = ui->box_element->currentText().toInt();
    if(tag == 0 || model.getElementPool().count(tag) == 0) return;

    saveUndoState();
    if(model.removeElement(tag)) {
        finishDeletion();
        updateElementList();
        markDirty();
    }
}

void ModelBuilder::on_button_remove_all_element_clicked() {
    if(model.getElementPool().empty()) return;

    saveUndoState();
    if(model.removeElement()) {
        finishDeletion();
        ui->input_element_tag->setValue(model.getNextElementTag());
        updateElementList();
        markDirty();
    }
}

void ModelBuilder::on_button_modify_node_clicked() {
    const auto index = ui->box_modify_type->currentIndex();
    const auto tag = ui->box_node->currentText().toInt();

    auto changed = false;

    if(0 == index) {
        if(tag != 0 && model.getNodePool().count(tag) != 0) {
            saveUndoState();
            changed = model.removeNode(tag);
            finishDeletion();
        }
    }
    else if(1 == index || 2 == index) {
        if(!highlighted_group.isEmpty()) {
            saveUndoState();
            for(const auto& I : highlighted_group) changed |= model.removeNode(I);
            finishDeletion();
        }
    }
    else if(3 == index) {
        auto a = 0.;
        auto b = 0.;
        auto c = 0.;
        if(tag <= 0 || model.getNodePool().count(tag) == 0) return;
        if(!read_double(ui->input_modify_node_a, a) || !read_double(ui->input_modify_node_b, b) || !read_double(ui->input_modify_node_c, c)) {
            warn(this, tr("Please enter valid coordinates."));
            return;
        }
        changed = model.changePosition(tag, QVector3D{static_cast<float>(a), static_cast<float>(b), static_cast<float>(c)});
    }

    ui->input_modify_node_a->setText("");
    ui->input_modify_node_b->setText("");
    ui->input_modify_node_c->setText("");

    updateNodeList();
    if(0 == index || 1 == index || 2 == index) updateElementList();

    if(changed) markDirty();
}

void ModelBuilder::on_button_add_node_clicked() {
    const auto tag = ui->input_node_tag->value();
    const auto nx = ui->input_nx->value();
    const auto ny = ui->input_ny->value();
    const auto nz = ui->input_nz->value();

    auto x = 0.;
    auto y = 0.;
    auto z = 0.;
    auto dx = 0.;
    auto dy = 0.;
    auto dz = 0.;

    if(tag <= 0 || nx <= 0 || ny <= 0 || nz <= 0) return;

    if(!read_double(ui->input_x, x) || !read_double(ui->input_y, y) || !read_double(ui->input_z, z) || !read_double(ui->input_dx, dx) || !read_double(ui->input_dy, dy) || !read_double(ui->input_dz, dz)) {
        warn(this, tr("Please enter valid node coordinates and spacing."));
        return;
    }

    const auto total = static_cast<long long>(nx) * ny * nz;
    if(total > 1000000) {
        warn(this, tr("Too many nodes are requested at once."));
        return;
    }
    if(static_cast<long long>(tag) + total - 1 > std::numeric_limits<int>::max()) {
        warn(this, tr("The resulting node tags exceed the supported range."));
        return;
    }

    // Reject the whole batch if any tag is already used, so a failure never
    // leaves a partially created grid behind.
    QVector<int> tags;
    tags.reserve(static_cast<int>(total));
    for(auto i = 0; i < nx; ++i)
        for(auto j = 0; j < ny; ++j)
            for(auto k = 0; k < nz; ++k) {
                const auto new_tag = tag + static_cast<int>((static_cast<long long>(i) * ny + j) * nz + k);
                if(model.getNodePool().count(new_tag) != 0) {
                    warn(this, tr("Node tag %1 is already in use.").arg(new_tag));
                    return;
                }
                tags.append(new_tag);
            }

    for(auto linear = 0; linear < tags.size(); ++linear) {
        const auto k = linear % nz;
        const auto j = linear / nz % ny;
        const auto i = linear / (nz * ny);
        const auto position = QVector3D{static_cast<float>(x + dx * i), static_cast<float>(y + dy * j), static_cast<float>(z + dz * k)};
        if(!model.add(tags.at(linear), Database::Node{position})) {
            warn(this, tr("Unable to create node %1.").arg(tags.at(linear)));
            break;
        }
    }

    ui->input_node_tag->setValue(model.getNextNodeTag());

    updateNodeList();

    markDirty();
}

void ModelBuilder::on_button_change_section_clicked() {
    const auto tag = ui->box_element->currentText().toInt();
    const auto sec_tag = ui->box_section_2->currentText().toInt();

    if(tag == 0 || sec_tag == 0) return;

    if(model.changeSection(tag, sec_tag)) markDirty();

    ui->canvas->repaint();
}

void ModelBuilder::on_button_clear_bc_clicked() {
    auto changed = false;

    for(const auto& [tag, node] : model.getNodePool())
        if(node.fixity.count(true) != 0) changed |= model.changeFixity(tag, QVector<bool>(6, false));

    ui->box_node_load->setCurrentIndex(0);
    ui->canvas->repaint();

    if(changed) markDirty();
}

void ModelBuilder::on_button_clear_load_clicked() {
    const auto type = ui->box_load_type->currentText();

    auto changed = false;

    for(const auto& [tag, node] : model.getNodePool()) {
        if(type == "Mass")
            changed |= model.changeMass(tag, 0.);
        else if(type == "Displacement")
            changed |= model.changeDisplacement(tag, QVector<double>(6, 0.));
        else
            changed |= model.changeLoad(tag, QVector<double>(6, 0.));
    }

    ui->box_node_load->setCurrentIndex(0);
    ui->canvas->repaint();

    if(changed) markDirty();
}

void ModelBuilder::on_button_add_bc_clicked() {
    const auto tag = ui->box_node_load->currentText().toInt();

    auto increx = 0;
    auto increy = 0;
    auto increz = 0;
    const auto repeatx = ui->input_bc_repeatx->value();
    const auto repeaty = ui->input_bc_repeaty->value();
    const auto repeatz = ui->input_bc_repeatz->value();

    if(tag <= 0) return;

    if(!read_int(ui->input_bc_increx, increx) || !read_int(ui->input_bc_increy, increy) || !read_int(ui->input_bc_increz, increz) || repeatx <= 0 || repeaty <= 0 || repeatz <= 0) {
        warn(this, tr("Please enter valid increment and repeat values."));
        return;
    }

    const auto x = ui->box_x->checkState() == Qt::Checked;
    const auto y = ui->box_y->checkState() == Qt::Checked;
    const auto z = ui->box_z->checkState() == Qt::Checked;
    const auto rx = ui->box_rx->checkState() == Qt::Checked;
    const auto ry = ui->box_ry->checkState() == Qt::Checked;
    const auto rz = ui->box_rz->checkState() == Qt::Checked;

    const auto total = static_cast<long long>(repeatx) * repeaty * repeatz;
    if(total > 1000000) {
        warn(this, tr("Too many nodes are requested at once."));
        return;
    }

    auto changed = false;
    for(auto i = 0; i < repeatx; ++i)
        for(auto j = 0; j < repeaty; ++j)
            for(auto k = 0; k < repeatz; ++k) {
                const auto target = static_cast<long long>(tag) + static_cast<long long>(i) * increx + static_cast<long long>(j) * increy + static_cast<long long>(k) * increz;
                if(target <= 0 || target > std::numeric_limits<int>::max()) continue;
                changed |= model.changeFixity(static_cast<int>(target), QVector<bool>{x, y, z, rx, ry, rz});
            }

    ui->box_node_load->setCurrentIndex(0);
    ui->canvas->repaint();

    if(changed) markDirty();
}

void ModelBuilder::on_button_add_load_clicked() {
    const auto tag = ui->box_node_load->currentText().toInt();

    auto increx = 0;
    auto increy = 0;
    auto increz = 0;
    const auto repeatx = ui->input_bc_repeatx->value();
    const auto repeaty = ui->input_bc_repeaty->value();
    const auto repeatz = ui->input_bc_repeatz->value();

    if(tag <= 0) return;

    if(!read_int(ui->input_bc_increx, increx) || !read_int(ui->input_bc_increy, increy) || !read_int(ui->input_bc_increz, increz) || repeatx <= 0 || repeaty <= 0 || repeatz <= 0) {
        warn(this, tr("Please enter valid increment and repeat values."));
        return;
    }

    const auto type = ui->box_load_type->currentText();

    auto x = 0.;
    auto y = 0.;
    auto z = 0.;
    auto rx = 0.;
    auto ry = 0.;
    auto rz = 0.;

    if(!read_double(ui->input_loadx, x)) {
        warn(this, tr("Please enter a valid value."));
        return;
    }
    if(type == "Mass" && x < 0.) {
        warn(this, tr("Mass cannot be negative."));
        return;
    }
    if(type != "Mass" && (!read_double(ui->input_loady, y) || !read_double(ui->input_loadz, z) || !read_double(ui->input_loadrx, rx) || !read_double(ui->input_loadry, ry) || !read_double(ui->input_loadrz, rz))) {
        warn(this, tr("Please enter valid load components."));
        return;
    }

    const auto total = static_cast<long long>(repeatx) * repeaty * repeatz;
    if(total > 1000000) {
        warn(this, tr("Too many nodes are requested at once."));
        return;
    }

    auto changed = false;
    for(auto i = 0; i < repeatx; ++i)
        for(auto j = 0; j < repeaty; ++j)
            for(auto k = 0; k < repeatz; ++k) {
                const auto target = static_cast<long long>(tag) + static_cast<long long>(i) * increx + static_cast<long long>(j) * increy + static_cast<long long>(k) * increz;
                if(target <= 0 || target > std::numeric_limits<int>::max()) continue;
                if(type == "Mass")
                    changed |= model.changeMass(static_cast<int>(target), x);
                else if(type == "Force")
                    changed |= model.changeLoad(static_cast<int>(target), QVector<double>{x, y, z, rx, ry, rz});
                else if(type == "Displacement")
                    changed |= model.changeDisplacement(static_cast<int>(target), QVector<double>{x, y, z, rx, ry, rz});
            }

    ui->box_node_load->setCurrentIndex(0);
    ui->canvas->repaint();

    if(changed) markDirty();
}

void ModelBuilder::on_button_add_element_clicked() {
    const auto tag = ui->input_element_tag->value();
    const auto sec_tag = ui->box_section->currentText().toInt();
    const auto nodei_tag = ui->box_node_i->currentText().toInt();
    const auto nodej_tag = ui->box_node_j->currentText().toInt();

    auto increix = 0;
    auto increjx = 0;
    auto increiy = 0;
    auto increjy = 0;
    auto increiz = 0;
    auto increjz = 0;

    const auto repeati = ui->input_repeati->value();
    const auto repeatj = ui->input_repeatj->value();
    const auto repeatk = ui->input_repeatk->value();
    const auto type = ui->box_element_type->currentText();
    const auto orient = type == "Wall" ? ui->box_orient->currentIndex() + 1 : 0;

    if(tag <= 0 || nodei_tag <= 0 || nodej_tag <= 0 || sec_tag <= 0 || repeati <= 0 || repeatj <= 0 || repeatk <= 0) return;

    if(!read_int(ui->input_increix, increix) || !read_int(ui->input_increjx, increjx) || !read_int(ui->input_increiy, increiy) || !read_int(ui->input_increjy, increjy) || !read_int(ui->input_increiz, increiz) || !read_int(ui->input_increjz, increjz)) {
        warn(this, tr("Please enter valid node increments."));
        return;
    }

    const auto is_wall = type == "Wall";
    const auto section_exists = is_wall ? model.getWallSectionPool().count(sec_tag) != 0 : model.getFrameSectionPool().count(sec_tag) != 0;
    if(!section_exists) {
        warn(this, tr("Section %1 does not exist.").arg(sec_tag));
        return;
    }

    const auto total = static_cast<long long>(repeati) * repeatj * repeatk;
    if(total > 1000000) {
        warn(this, tr("Too many elements are requested at once."));
        return;
    }
    if(static_cast<long long>(tag) + total - 1 > std::numeric_limits<int>::max()) {
        warn(this, tr("The resulting element tags exceed the supported range."));
        return;
    }

    // Validate the whole batch before inserting anything.
    for(auto linear = 0; linear < total; ++linear) {
        const auto k = static_cast<int>(linear % repeatk);
        const auto j = static_cast<int>(linear / repeatk % repeatj);
        const auto i = static_cast<int>(linear / (static_cast<long long>(repeatk) * repeatj));

        const auto new_i = static_cast<long long>(nodei_tag) + static_cast<long long>(i) * increix + static_cast<long long>(j) * increiy + static_cast<long long>(k) * increiz;
        const auto new_j = static_cast<long long>(nodej_tag) + static_cast<long long>(i) * increjx + static_cast<long long>(j) * increjy + static_cast<long long>(k) * increjz;

        if(new_i <= 0 || new_j <= 0 || new_i > std::numeric_limits<int>::max() || new_j > std::numeric_limits<int>::max()) {
            warn(this, tr("The resulting node tags exceed the supported range."));
            return;
        }
        if(new_i == new_j || model.getNodePool().count(static_cast<int>(new_i)) == 0 || model.getNodePool().count(static_cast<int>(new_j)) == 0) {
            warn(this, tr("The elements would reference invalid nodes."));
            return;
        }
        if(model.getElementPool().count(tag + static_cast<int>(linear)) != 0) {
            warn(this, tr("Element tag %1 is already in use.").arg(tag + static_cast<int>(linear)));
            return;
        }
    }

    for(auto linear = 0; linear < total; ++linear) {
        const auto k = static_cast<int>(linear % repeatk);
        const auto j = static_cast<int>(linear / repeatk % repeatj);
        const auto i = static_cast<int>(linear / (static_cast<long long>(repeatk) * repeatj));

        const auto new_i = static_cast<int>(nodei_tag + static_cast<long long>(i) * increix + static_cast<long long>(j) * increiy + static_cast<long long>(k) * increiz);
        const auto new_j = static_cast<int>(nodej_tag + static_cast<long long>(i) * increjx + static_cast<long long>(j) * increjy + static_cast<long long>(k) * increjz);

        if(!model.add(tag + static_cast<int>(linear), Database::Element(sec_tag, QVector<int>{new_i, new_j}, type, orient))) {
            warn(this, tr("Unable to create element %1.").arg(tag + static_cast<int>(linear)));
            break;
        }
    }

    ui->input_element_tag->setValue(model.getNextElementTag());

    updateElementList();

    ui->box_node_i->setCurrentIndex(0);
    ui->box_node_j->setCurrentIndex(0);

    markDirty();
}

void ModelBuilder::on_button_add_wall_section_clicked() {
    const auto tag = ui->input_wall_section_tag->value();

    if(tag <= 0) return;

    auto parameter = QVector<double>(18, 0.);
    const std::array<QLineEdit*, 18> inputs{
        ui->input_ls, ui->input_ds, ui->input_es, ui->input_ys, ui->input_th, ui->input_dl,
        ui->input_q0t, ui->input_q1t, ui->input_q2t, ui->input_xkt, ui->input_dmaxt, ui->input_sdft,
        ui->input_q0p, ui->input_q1p, ui->input_q2p, ui->input_xkp, ui->input_dmaxp, ui->input_sdfp
    };

    for(auto i = 0; i < parameter.size(); ++i)
        if(!read_double(inputs.at(i), parameter[i])) {
            warn(this, tr("Please enter valid wall section parameters."));
            return;
        }

    if(!model.add<Database::WallSection>(tag, Database::WallSection{parameter})) {
        warn(this, tr("Unable to create wall section %1. The tag may already be in use.").arg(tag));
        return;
    }

    ui->input_wall_section_tag->setValue(model.getNextWallSectionTag());

    updateWallSectionList();

    markDirty();
}

void ModelBuilder::on_button_add_frame_section_clicked() {
    const auto tag = ui->input_frame_section_tag->value();

    if(tag <= 0) return;

    auto parameter = QVector<double>(4, 0.);
    if(!read_double(ui->input_e, parameter[0]) || !read_double(ui->input_g, parameter[1]) || !read_double(ui->input_w, parameter[2]) || !read_double(ui->input_h, parameter[3])) {
        warn(this, tr("Please enter valid frame section parameters."));
        return;
    }

    const auto type = ui->box_material_type->currentText();

    if(!model.add<Database::FrameSection>(tag, Database::FrameSection{type, std::move(parameter)})) {
        warn(this, tr("Unable to create frame section %1. The tag may already be in use.").arg(tag));
        return;
    }

    ui->input_frame_section_tag->setValue(model.getNextFrameSectionTag());

    updateFrameSectionList();

    markDirty();
}

void ModelBuilder::on_reset_model_clicked() {
    if(!maybeSaveChanges()) return;

    model.replaceWith(Database());
    undo_stack.clear();

    saved_file_name.clear();

    resetHighlightState();
    refreshModelView();

    ui->input_node_tag->setValue(1);
    ui->input_frame_section_tag->setValue(1);
    ui->input_wall_section_tag->setValue(1);
    ui->input_element_tag->setValue(1);

    ui->canvas->resetView();

    saved = true;
    updateUndoAction();
    updateWindowTitle();
    resetSolverStatus();
}

void ModelBuilder::on_box_element_type_currentTextChanged(const QString& F) {
    if(F == "Wall") {
        updateWallSectionList();
        ui->box_orient->setEnabled(true);
    }
    else {
        updateFrameSectionList();
        ui->box_orient->setEnabled(false);
    }
}

void ModelBuilder::on_box_element_currentTextChanged(const QString& F) {
    ui->box_section_2->clear();

    const auto ele_tag = F.toInt();

    if(ele_tag == 0) return;

    const auto it = model.getElementPool().find(ele_tag);
    if(it == model.getElementPool().end()) return;

    for(const auto& I : (it->second.type == Database::Element::Type::Wall ? model.getWallSectionTag() : model.getFrameSectionTag())) { ui->box_section_2->addItem(QString::number(I)); }
}

void ModelBuilder::on_box_load_type_currentTextChanged(const QString& F) {
    if(F == "Mass") {
        ui->label_loadx->setText("Mass");
        ui->label_loady->setText("");
        ui->label_loadz->setText("");
        ui->label_loadrx->setText("");
        ui->label_loadry->setText("");
        ui->label_loadrz->setText("");
        ui->input_loady->setDisabled(true);
        ui->input_loadz->setDisabled(true);
        ui->input_loadrx->setDisabled(true);
        ui->input_loadry->setDisabled(true);
        ui->input_loadrz->setDisabled(true);
        ui->label_loady->setDisabled(true);
        ui->label_loadz->setDisabled(true);
        ui->label_loadrx->setDisabled(true);
        ui->label_loadry->setDisabled(true);
        ui->label_loadrz->setDisabled(true);
    }
    else {
        ui->label_loadx->setText("X");
        ui->label_loady->setText("Y");
        ui->label_loadz->setText("Z");
        ui->label_loadrx->setText("RX");
        ui->label_loadry->setText("RY");
        ui->label_loadrz->setText("RZ");
        ui->input_loady->setDisabled(false);
        ui->input_loadz->setDisabled(false);
        ui->input_loadrx->setDisabled(false);
        ui->input_loadry->setDisabled(false);
        ui->input_loadrz->setDisabled(false);
        ui->label_loady->setDisabled(false);
        ui->label_loadz->setDisabled(false);
        ui->label_loadrx->setDisabled(false);
        ui->label_loadry->setDisabled(false);
        ui->label_loadrz->setDisabled(false);
    }
}

void ModelBuilder::on_input_relf_textChanged(const QString& t) {
    if(model.changeTolerance(0, t)) markDirty();
}

void ModelBuilder::on_input_relx_textChanged(const QString& t) {
    if(model.changeTolerance(1, t)) markDirty();
}

void ModelBuilder::on_input_relu_textChanged(const QString& t) {
    if(model.changeTolerance(2, t)) markDirty();
}

void ModelBuilder::on_input_absf_textChanged(const QString& t) {
    if(model.changeTolerance(3, t)) markDirty();
}

void ModelBuilder::on_input_absx_textChanged(const QString& t) {
    if(model.changeTolerance(4, t)) markDirty();
}

void ModelBuilder::on_input_absu_textChanged(const QString& t) {
    if(model.changeTolerance(5, t)) markDirty();
}

void ModelBuilder::on_box_section_textHighlighted(const QString& F) {
    ui->label_section_info->clear();

    const auto sec_tag = F.toInt();

    if(sec_tag == 0) return;

    QString text;

    if(ui->box_element_type->currentText() != "Wall") {
        const auto it = model.getFrameSectionPool().find(sec_tag);
        if(it == model.getFrameSectionPool().end()) return;
        const auto& t_para = it->second.parameter;
        text = tr("Selected Frame Section Info:\nTag:\t%1\nParameters:\n\t%2\t%3\t%4\t%5").arg(sec_tag).arg(t_para.value(0)).arg(t_para.value(1)).arg(t_para.value(2)).arg(t_para.value(3));
    }
    else {
        const auto it = model.getWallSectionPool().find(sec_tag);
        if(it == model.getWallSectionPool().end()) return;
        const auto& t_para = it->second.parameter;
        text = tr("Selected Wall Section Info:\nTag:\t%1\nParameters:\n\t%2\t%3\t%4\t%5\t%6\t%7").arg(sec_tag).arg(t_para.value(0)).arg(t_para.value(1)).arg(t_para.value(2)).arg(t_para.value(3)).arg(t_para.value(4)).arg(t_para.value(5));
        text += tr("\n\t%1\t%2\t%3\t%4\t%5\t%6").arg(t_para.value(6)).arg(t_para.value(7)).arg(t_para.value(8)).arg(t_para.value(9)).arg(t_para.value(10)).arg(t_para.value(11));
        text += tr("\n\t%1\t%2\t%3\t%4\t%5\t%6").arg(t_para.value(12)).arg(t_para.value(13)).arg(t_para.value(14)).arg(t_para.value(15)).arg(t_para.value(16)).arg(t_para.value(17));
    }

    ui->label_section_info->setText(text);
}

void ModelBuilder::on_box_section_2_textHighlighted(const QString& F) {
    ui->label_section_info->clear();

    const auto sec_tag = F.toInt();
    const auto ele_tag = ui->box_element->currentText().toInt();

    if(sec_tag == 0 || ele_tag == 0) return;

    const auto it_element = model.getElementPool().find(ele_tag);
    if(it_element == model.getElementPool().end()) return;

    QString text;

    if(it_element->second.type != Database::Element::Type::Wall) {
        const auto it = model.getFrameSectionPool().find(sec_tag);
        if(it == model.getFrameSectionPool().end()) return;
        const auto& t_para = it->second.parameter;
        text = tr("Selected Frame Section Info:\nTag:\t%1\nParameters:\n\t%2\t%3\t%4\t%5").arg(sec_tag).arg(t_para.value(0)).arg(t_para.value(1)).arg(t_para.value(2)).arg(t_para.value(3));
    }
    else {
        const auto it = model.getWallSectionPool().find(sec_tag);
        if(it == model.getWallSectionPool().end()) return;
        const auto& t_para = it->second.parameter;
        text = tr("Selected Wall Section Info:\nTag:\t%1\nParameters:\n\t%2\t%3\t%4\t%5\t%6\t%7").arg(sec_tag).arg(t_para.value(0)).arg(t_para.value(1)).arg(t_para.value(2)).arg(t_para.value(3)).arg(t_para.value(4)).arg(t_para.value(5));
        text += tr("\n\t%1\t%2\t%3\t%4\t%5\t%6").arg(t_para.value(6)).arg(t_para.value(7)).arg(t_para.value(8)).arg(t_para.value(9)).arg(t_para.value(10)).arg(t_para.value(11));
        text += tr("\n\t%1\t%2\t%3\t%4\t%5\t%6").arg(t_para.value(12)).arg(t_para.value(13)).arg(t_para.value(14)).arg(t_para.value(15)).arg(t_para.value(16)).arg(t_para.value(17));
    }

    ui->label_section_info->setText(text);
}

void ModelBuilder::on_input_wall_section_tag_textChanged(const QString&) {
    ui->input_ls->clear();
    ui->input_ds->clear();
    ui->input_es->clear();
    ui->input_ys->clear();
    ui->input_th->clear();
    ui->input_dl->clear();

    ui->input_q0t->clear();
    ui->input_q1t->clear();
    ui->input_q2t->clear();
    ui->input_xkt->clear();
    ui->input_dmaxt->clear();
    ui->input_sdft->clear();

    ui->input_q0p->clear();
    ui->input_q1p->clear();
    ui->input_q2p->clear();
    ui->input_xkp->clear();
    ui->input_dmaxp->clear();
    ui->input_sdfp->clear();
}

void ModelBuilder::on_input_frame_section_tag_textChanged(const QString&) {
    ui->input_e->clear();
    ui->input_g->clear();
    ui->input_w->clear();
    ui->input_h->clear();
}

void ModelBuilder::on_box_frame_section_textHighlighted(const QString& F) {
    ui->label_section_info_2->clear();

    const auto tag = F.toInt();
    if(tag == 0) return;

    const auto it = model.getFrameSectionPool().find(tag);
    if(it == model.getFrameSectionPool().end()) return;

    const auto& t_para = it->second.parameter;
    const QString text = tr("Selected Frame Section Info:\nTag:\t%1\nParameters:\n\t%2\t%3\t%4\t%5").arg(tag).arg(t_para.value(0)).arg(t_para.value(1)).arg(t_para.value(2)).arg(t_para.value(3));

    ui->label_section_info_2->setText(text);
}

void ModelBuilder::on_box_wall_section_textHighlighted(const QString& F) {
    ui->label_section_info_2->clear();

    const auto tag = F.toInt();
    if(tag == 0) return;

    const auto it = model.getWallSectionPool().find(tag);
    if(it == model.getWallSectionPool().end()) return;

    const auto& t_para = it->second.parameter;
    auto text = tr("Selected Wall Section Info:\nTag:\t%1\nParameters:\n\t%2\t%3\t%4\t%5\t%6\t%7").arg(tag).arg(t_para.value(0)).arg(t_para.value(1)).arg(t_para.value(2)).arg(t_para.value(3)).arg(t_para.value(4)).arg(t_para.value(5));
    text += tr("\n\t%1\t%2\t%3\t%4\t%5\t%6").arg(t_para.value(6)).arg(t_para.value(7)).arg(t_para.value(8)).arg(t_para.value(9)).arg(t_para.value(10)).arg(t_para.value(11));
    text += tr("\n\t%1\t%2\t%3\t%4\t%5\t%6").arg(t_para.value(12)).arg(t_para.value(13)).arg(t_para.value(14)).arg(t_para.value(15)).arg(t_para.value(16)).arg(t_para.value(17));

    ui->label_section_info_2->setText(text);
}

void ModelBuilder::on_box_element_textHighlighted(const QString& F) {
    ui->label_section_info->clear();

    const auto ele_tag = F.toInt();

    if(ele_tag == 0) return;

    const auto it_element = model.getElementPool().find(ele_tag);
    if(it_element == model.getElementPool().end()) return;

    const auto& t_ele = it_element->second;

    auto text = tr("Selected Element Info:\nTag:\t%1").arg(ele_tag);
    text += tr("\nConnects nodes:\t%1\t%2").arg(t_ele.encoding.value(0)).arg(t_ele.encoding.value(1));

    if(t_ele.type == Database::Element::Type::Wall) {
        const auto it = model.getWallSectionPool().find(t_ele.section_tag);
        if(it != model.getWallSectionPool().end()) {
            const auto& t_para = it->second.parameter;
            text += tr("\nWall Section Info:\nTag:\t%1\nParameters:\n\t%2\t%3\t%4\t%5\t%6\t%7").arg(t_ele.section_tag).arg(t_para.value(0)).arg(t_para.value(1)).arg(t_para.value(2)).arg(t_para.value(3)).arg(t_para.value(4)).arg(t_para.value(5));
            text += tr("\n\t%1\t%2\t%3\t%4\t%5\t%6").arg(t_para.value(6)).arg(t_para.value(7)).arg(t_para.value(8)).arg(t_para.value(9)).arg(t_para.value(10)).arg(t_para.value(11));
            text += tr("\n\t%1\t%2\t%3\t%4\t%5\t%6").arg(t_para.value(12)).arg(t_para.value(13)).arg(t_para.value(14)).arg(t_para.value(15)).arg(t_para.value(16)).arg(t_para.value(17));
        }
        text += tr("\nSection Orientation:\t%1").arg(t_ele.orient == 1 ? "X" : "Y");
    }
    else {
        const auto it = model.getFrameSectionPool().find(t_ele.section_tag);
        if(it != model.getFrameSectionPool().end()) {
            const auto& t_para = it->second.parameter;
            text += tr("\nFrame Section Info:\nTag:\t%1\nParameters:\n\t%2\t%3\t%4\t%5").arg(t_ele.section_tag).arg(t_para.value(0)).arg(t_para.value(1)).arg(t_para.value(2)).arg(t_para.value(3));
        }
    }

    ui->label_section_info->setText(text);
}

void ModelBuilder::on_check_accx_clicked(const bool checked) {
    if(!checked) {
        ui->input_accx->clear();
        ui->input_accx->setEnabled(false);
        if(model.changeAccxRecord("")) markDirty();
        return;
    }

    QFileDialog dialog(this);
    dialog.setFileMode(QFileDialog::ExistingFile);

    if(!dialog.exec() || dialog.selectedFiles().size() != 1) {
        const QSignalBlocker blocker(ui->check_accx);
        ui->check_accx->setChecked(false);
        ui->input_accx->clear();
        ui->input_accx->setEnabled(false);
        return;
    }

    const auto name = QFileInfo(dialog.selectedFiles().first()).fileName();
    ui->input_accx->setText(name);
    ui->input_accx->setEnabled(true);
    if(model.changeAccxRecord(name)) markDirty();
}

void ModelBuilder::on_check_accy_clicked(const bool checked) {
    if(!checked) {
        ui->input_accy->clear();
        ui->input_accy->setEnabled(false);
        if(model.changeAccyRecord("")) markDirty();
        return;
    }

    QFileDialog dialog(this);
    dialog.setFileMode(QFileDialog::ExistingFile);

    if(!dialog.exec() || dialog.selectedFiles().size() != 1) {
        const QSignalBlocker blocker(ui->check_accy);
        ui->check_accy->setChecked(false);
        ui->input_accy->clear();
        ui->input_accy->setEnabled(false);
        return;
    }

    const auto name = QFileInfo(dialog.selectedFiles().first()).fileName();
    ui->input_accy->setText(name);
    ui->input_accy->setEnabled(true);
    if(model.changeAccyRecord(name)) markDirty();
}

void ModelBuilder::on_button_select_clicked() {
    QFileDialog dialog(this);
    dialog.setFileMode(QFileDialog::ExistingFile);
    dialog.setNameFilter(tr("Executables (*);;All files (*)"));
    if(!dialog.exec() || dialog.selectedFiles().size() != 1) return;
    ui->label_exe->setText(dialog.selectedFiles().first());
}

void ModelBuilder::on_button_run_clicked() {
    auto path = ui->label_exe->text();

    if(path.isEmpty()) {
        const auto dir = QCoreApplication::applicationDirPath();
#ifdef Q_OS_WIN
        const QStringList core_names{
            QStringLiteral("pb3d-solver-fortran.exe"),
            QStringLiteral("pb3d-solver-cpp.exe"),
        };
#else
        const QStringList core_names{
            QStringLiteral("pb3d-solver-fortran"),
            QStringLiteral("pb3d-solver-cpp"),
        };
#endif
        for(const auto& core_name : core_names) {
            const auto candidate = dir + '/' + core_name;
            if(!QFileInfo(candidate).isExecutable()) continue;
            path = candidate;
            ui->label_exe->setText(path);
            ui->label_exe->update();
            break;
        }
    }

    if(path.isEmpty() || !QFileInfo(path).isExecutable()) {
        QMessageBox::critical(this, tr("Error"), tr("Please select the correct executable first."));
        return;
    }

    if(!saved) {
        const auto choice = QMessageBox::question(this, tr("Unsaved changes"), tr("The model has unsaved changes. Save before running the analysis?"), QMessageBox::Save | QMessageBox::Cancel, QMessageBox::Save);
        if(choice != QMessageBox::Save) return;

        if(saved_file_name.isEmpty())
            writeOutput();
        else if(model.saveModel(saved_file_name)) {
            saved = true;
            updateWindowTitle();
        }
        else {
            QMessageBox::critical(this, tr("Error"), tr("Failed to save the model to\n%1").arg(saved_file_name));
            return;
        }

        if(!saved) return;
    }

    if(saved_file_name.isEmpty()) {
        QMessageBox::information(this, tr("Note"), tr("Please save the model first."));
        writeOutput();
        if(!saved || saved_file_name.isEmpty()) return;
    }

    if(solver_process.state() != QProcess::NotRunning) return;

    const QFileInfo file(saved_file_name);
    const auto model_directory = file.absolutePath();

    solver_result_directory = model_directory;
    solver_start_ms = QDateTime::currentMSecsSinceEpoch();
    solver_output.clear();
    solver_elapsed.start();
    solver_timer.start();

    ui->label_solver_status->setText(tr("Solver is running..."));
    ui->label_solver_elapsed->setText(tr("0.0 s"));
    ui->label_solver_results->setText(tr("Waiting for the solver to finish..."));
    ui->progress_solver->setRange(0, 0);
    ui->button_run->setText(tr("Running..."));
    ui->button_run->setEnabled(false);
    ui->button_select->setEnabled(false);

    solver_process.setWorkingDirectory(model_directory);
    solver_process.start(path, QStringList{file.fileName(), file.absolutePath()});
}
