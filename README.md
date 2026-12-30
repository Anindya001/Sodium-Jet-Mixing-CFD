# Seven-jet CFD: OpenFOAM verification

This public repository contains a generic synthetic geometry and software verification workflow. It contains no plant data, dimensions or operating conditions. It is not a validated physical mixing model.

The first CI stage installs OpenFOAM 12 on Ubuntu 24.04, runs its official backward-facing-step tutorial and checks a generated coarse seven-inlet mesh. The inlet patches are rasterised, with no upstream nozzle passage. No production velocity sweep or thermal mixing estimate is enabled.

Edit `config/geometry.json` for generic software tests; actual or restricted information should remain in an appropriately authorised private environment. The workflow may be launched using Actions > OpenFOAM installation and geometry checks > Run workflow.

Installation reference: https://openfoam.org/download/12-ubuntu/
