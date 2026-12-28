Licenses
===============================================================================

If not stated otherwise explicitly, the following licenses apply.


### Simulation

The **main simulation** is licensed under the **GPLv3+**. See
[COPYING](COPYING). That affects:
 - `include/plasmasim`
 - `share/plasmasim`


### Device library

The **device library** is licensed under the **LGPLv3+**. See
[COPYING.LESSER](COPYING.LESSER). That affects:
 - `include/acclib`


### Third party software

The `thirdParty/` directory holds bundled copies of (GPL-) compatible
libraries, each under its own license:

 - `thirdParty/alpaka`: header-only C++20 accelerator abstraction library,
   *MPL-2.0* (see `thirdParty/alpaka/LICENSE`).
 - `thirdParty/mallocMC`: memory allocator for many-core accelerators,
   *MIT License* (see `thirdParty/mallocMC/LICENSE`).
 - `thirdParty/cmake-modules`: CMake find modules, *ISC license*.
 - `thirdParty/nlohmann_json`: JSON library, *MIT License*
   (see `thirdParty/nlohmann_json/LICENSE.MIT`).
 - `thirdParty/toml11`: TOML library, *MIT License* (see `thirdParty/toml11/LICENSE`).
