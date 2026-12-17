## Swiss Ephemeris 3 for Windows

The folder windows
https://github.com/aloistr/swisseph3/tree/main/windows
contains

	swedll32.dll, swedll32.lib	32-bit DLL and its import library
	swedll64.dll, swedll64.lib	64-bit DLL and its import library
	swetest.exe	test program swetest (64 bit, uses swedll64.dll)
	swevents.exe	program swevents for planetary phenomena (64 bit, uses swedll64.dll)
	swewin32.exe	small Windows sample program (32 bit, uses swedll32.dll)
	swewin/	source code of swewin32.exe
	vb/	declarations of the DLL functions for Visual Basic and VBA (e.g. Excel):
		swedecl.txt for the 32-bit DLL, swedecl64.txt (PtrSafe) for the 64-bit DLL
	build.sh	the script that built the DLLs and programs

Version 3.02.00, built from the sources of this repository.

### Using the DLLs

A program finds the DLL in its own folder or in a folder of the PATH.

The DLLs have the same names and export the same functions as the DLLs of
Swiss Ephemeris 2.10.04. The functions use the calling convention __stdcall;
the 32-bit DLL exports decorated names (e.g. _swe_calc@24), as required by VBA.

C and C++: include swephexp.h with -DUSE_DLL (it includes swedll.h; both
headers and sweodef.h are in the main folder of this repository) and link
with swedll32.lib or swedll64.lib.

### Threads

Since 8 December 2026 the DLLs keep the data of the library per thread
(thread-local storage), as the library does on Linux and macOS: several
threads can compute at the same time. Settings such as swe_set_ephe_path(),
swe_set_topo() or swe_set_sid_mode() apply only to the thread that calls
them; each thread must make its own settings. Before, all threads shared
these data, and calculations in parallel threads could crash.

### Ephemeris files

The ephemeris for 1200 CE to 2400 CE (files sepl_12.se3 and sepl_18.se3) is
built into the DLLs; for this time range no ephemeris files are needed. For
other years, install the files sepl_*.se3 and seplm*.se3 of folder ephe;
for asteroid files (.se1) see the readme of this repository. The fixed
stars and fictitious bodies are also built in; the files sefstars.txt and
seorbel.txt (folder ephe/optional) are needed only to change their data.

The default ephemeris path on Windows is \sweph\ephe\ on the current drive.
A program can set another path with swe_set_ephe_path(); the environment
variable SE_EPHE_PATH overrides both. swetest also accepts the option
-edirPATH.

### How the files are built

On Linux, with clang-cl (the clang compiler with the command-line options of
Microsoft's compiler) and lld-link (the LLVM linker for Windows programs),
with the Microsoft C runtime and Windows SDK from xwin; see build.sh. The
compiler settings are those of the Visual Studio projects of release 2.10.04:
optimization /O2, C runtime linked statically (/MT), MAKE_DLL for the DLLs,
USE_DLL for the programs. The DLLs need only KERNEL32.dll.
