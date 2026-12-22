# Changelog

## Since December 2021

### Added
- A C++20 analysis core alongside the original Fortran core, with OpenMP support and CMake builds.
- A right-click context menu in the 3D view, left-click selection highlighting, multi-level undo for deletions, and menu shortcuts.
- Configurable UI scaling (50%–300%) for high-DPI displays, saved between sessions.
- Live solver status in the Analysis tab showing running state, elapsed time, and ready result files.
- Grid, BC, and Load visibility toggles in the Settings tab.
- GitLab CI/CD build jobs and automatic mirror syncing to GitLab and Codeberg.

### Changed
- Modernized the interface theme and 3D viewport rendering.
- Walls are shown as translucent panels, beams as rectangular bars, and nodes/masses as depth-aware spheres.
- Added lighting, shadows, and clearer rendering overlays to the 3D view.
- Renamed the solvers to `pb3d-solver-fortran` and `pb3d-solver-cpp`; both are included in releases.
- Linux releases now bundle Qt dependencies.

### Fixed
- Saving and loading are more reliable, with validation, atomic saves, and unsaved-change prompts.
- Deleting nodes now also removes dependent elements.
- Improved model input validation, numeric handling, and rendering consistency.
- Clicking overlapping elements now selects the frontmost one, and undoing a deletion clears stale highlight colours.
- Fixed example wall and accelerogram headers.
