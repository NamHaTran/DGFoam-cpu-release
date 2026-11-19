# Installation

This page explains how to build DGFoam from source.

DGFoam is developed on top of **OpenFOAM**. Therefore, OpenFOAM must be installed and compiled before building DGFoam.

DGFoam uses several OpenFOAM components, including:

- mesh handling,
- field input/output,
- dictionaries,
- case organization,
- the `wmake` build system,
- OpenFOAM libraries.

The recommended OpenFOAM distribution is the **OpenFOAM.com** version.

For OpenFOAM installation, please refer to the official OpenFOAM.com documentation:

[OpenFOAM.com Download and Installation](https://www.openfoam.com/download)

For building OpenFOAM from source, please refer to:

[OpenFOAM Installation From Source](https://www.openfoam.com/download/openfoam-installation-from-source)

---

## 1. Install and compile OpenFOAM

Before compiling DGFoam, OpenFOAM must be installed and compiled successfully.

After OpenFOAM is installed, load the OpenFOAM environment by sourcing the `etc/bashrc` file:

```bash
source /path/to/OpenFOAM/OpenFOAM-vXXXX/etc/bashrc
```

Replace `/path/to/OpenFOAM/OpenFOAM-vXXXX` with your actual OpenFOAM installation path.

For example:

```bash
source ~/OpenFOAM/OpenFOAM-v2412/etc/bashrc
```

After sourcing OpenFOAM, check that the OpenFOAM environment is available:

```bash
foamVersion
```

You can also check whether the OpenFOAM build system is available:

```bash
wmake -help
```

If these commands work, the OpenFOAM environment is ready.

---

## 2. Clone DGFoam

Clone the DGFoam repository:

```bash
git clone https://github.com/NamHaTran/DGFoam.git
```

Enter the DGFoam directory:

```bash
cd DGFoam
```

---

## 3. Source OpenFOAM before compiling DGFoam

Before compiling DGFoam, make sure the OpenFOAM environment is loaded in the current terminal.

If OpenFOAM has not been sourced yet, run:

```bash
source /path/to/OpenFOAM/OpenFOAM-vXXXX/etc/bashrc
```

Example:

```bash
source ~/OpenFOAM/OpenFOAM-v2412/etc/bashrc
```

This step is required because DGFoam uses OpenFOAM libraries and the OpenFOAM `wmake` build system.

---

## 4. Compile DGFoam

From the DGFoam root directory, source file bashrc of DGFoam by running

```bash
source etc/bashrc
```

Then, to compile DGFoam, run:

```bash
./AllwmakeCPU
```

This script builds the CPU libraries, utilities and CPU solvers with OpenFOAM
`wmake`. To build CPU prerequisites and both GPU solvers, use:

```bash
BUILD_JOBS=8 ./AllmakeAll all
```

The GPU build uses CMake 3.24 or newer and a CUDA toolkit. `AllmakeGPU` can
build only GPU targets after CPU prerequisites exist. See
[Build System](developer-guide/build-system.md) for target selection, CUDA
architectures and build-mode compatibility.

If the compilation finishes without errors, DGFoam is ready to use.

---

## 5. Typical installation workflow

A typical workflow is:

```bash
# Source OpenFOAM
source ~/OpenFOAM/OpenFOAM-v2412/etc/bashrc

# Clone DGFoam
git clone https://github.com/NamHaTran/DGFoam.git

# Enter DGFoam
cd DGFoam

# Source DGFOA
source etc/bashrc

# Compile DGFoam
./AllwmakeCPU
```

---

## 6. Notes

DGFoam must be compiled with the same OpenFOAM environment that will be used to run DGFoam cases.

If you open a new terminal, source OpenFOAM and DGFoam again before compiling or running DGFoam:

```bash
source /path/to/OpenFOAM/OpenFOAM-vXXXX/etc/bashrc
source /path/to/DGFOAM/etc/bashrc
```

If you want OpenFOAM to be loaded automatically when opening a terminal, you can add the source commands to your shell configuration file, for example:

```bash
echo 'source ~/OpenFOAM/OpenFOAM-v2412/etc/bashrc' >> ~/.bashrc
echo 'source /path/to/DGFOAM/etc/bashrc' >> ~/.bashrc
```

Then reload the shell configuration:

```bash
source ~/.bashrc
```

---

## 7. Troubleshooting

### `wmake: command not found`

This usually means the OpenFOAM environment has not been loaded.

Run:

```bash
source /path/to/OpenFOAM/OpenFOAM-vXXXX/etc/bashrc
```

Then check again:

```bash
wmake -help
```

---

### `foamVersion: command not found`

This also means that OpenFOAM has not been sourced correctly.

Check the OpenFOAM path and source the correct `etc/bashrc` file:

```bash
source /path/to/OpenFOAM/OpenFOAM-vXXXX/etc/bashrc
```

---

### OpenFOAM libraries are not found

Make sure that the same OpenFOAM version is used for compiling and running DGFoam.

Check the active OpenFOAM version:

```bash
foamVersion
```

Then clean and rebuild DGFoam if necessary.

---

### Permission denied when running `AllwmakeCPU`

If `AllwmakeCPU` is not executable, run:

```bash
chmod +x AllwmakeCPU
```

Then compile again:

```bash
./AllwmakeCPU
```
