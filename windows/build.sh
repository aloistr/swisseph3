#!/bin/sh
# build.sh: build the Windows files of Swiss Ephemeris 3 on Linux with
# clang-cl and lld-link (LLVM), without Wine, Visual Studio or MinGW.
# Microsoft CRT and Windows SDK come from xwin
# (https://github.com/Jake-Shadle/xwin); the Microsoft license must have been
# accepted by the person who runs xwin.
# Prerequisites (as80, 2026-12-02: clang 22.1.8, lld 22.1.8, xwin 0.10.0):
#   cargo install xwin --locked
#   xwin --accept-license --arch x86,x86_64 splat --output $HOME/xwin
# Compiler settings as for the DLLs of release 2.10.04 (official Visual Studio
# projects, Release): optimization /O2, C runtime linked statically (/MT).
#   DLL:      WIN32 NDEBUG _WINDOWS MAKE_DLL; calling convention __stdcall,
#             so the 32-bit exports are decorated (_swe_calc@24)
#   programs: WIN32 NDEBUG _CONSOLE (swewin: _WINDOWS) USE_DLL; they call the
#             library through the DLL
# Output in build/:
#   swedll32.dll, swedll32.lib   32-bit DLL and import library
#   swedll64.dll, swedll64.lib   64-bit DLL and import library
#   swetest.exe, swevents.exe    64-bit console programs, use swedll64.dll
#   swewin32.exe                 32-bit Windows program, uses swedll32.dll
#   test/swetest32.exe           32-bit swetest for testing swedll32.dll (not distributed)
# usage: cd windows && ./build.sh
XW=${XW:-$HOME/xwin}
SRCDIR=..
OUT=build
SRC="sweph swephlib swejpl swemmoon swemplan swehouse swecl swedate swehel swecross swefixstar swesid swefile sweapp sepl_12 sepl_18 sefstars_dat seorbel_dat"
INC="/imsvc $XW/crt/include /imsvc $XW/sdk/include/ucrt /imsvc $XW/sdk/include/um /imsvc $XW/sdk/include/shared"
DEFDLL="/DWIN32 /DNDEBUG /D_WINDOWS /DMAKE_DLL"
DEFPRG="/DWIN32 /DNDEBUG /D_CONSOLE /DUSE_DLL /D_CRT_SECURE_NO_WARNINGS /D_CRT_NONSTDC_NO_DEPRECATE"
DEFWIN="/DWIN32 /DNDEBUG /D_WINDOWS /DUSE_DLL /D_CRT_SECURE_NO_WARNINGS /D_CRT_NONSTDC_NO_DEPRECATE"
mkdir -p $OUT/test || exit 1
# libpath: xwin library directory ($1 = x86 or x86_64)
libpath() {
  echo "/libpath:$XW/crt/lib/$1 /libpath:$XW/sdk/lib/um/$1 /libpath:$XW/sdk/lib/ucrt/$1"
}
# DLLs; arguments: xwin library dir, file suffix, clang target cpu, lld-link machine
for cfg in "x86 32 i386 x86" "x86_64 64 x86_64 x64"; do
  set -- $cfg
  od=$OUT/objdll$2
  mkdir -p $od || exit 1
  for f in $SRC; do
    clang-cl --target=$3-pc-windows-msvc /nologo /O2 /MT $DEFDLL $INC /I$SRCDIR \
      /c $SRCDIR/$f.c /Fo$od/$f.obj || exit 1
  done
  lld-link /nologo /dll /machine:$4 /out:$OUT/swedll$2.dll $od/*.obj $(libpath $1) || exit 1
done
# console programs; arguments: xwin library dir, file suffix, clang target cpu, lld-link machine, source:exe
for cfg in "x86_64 64 x86_64 x64 swetest:swetest" "x86_64 64 x86_64 x64 swevents:swevents" \
           "x86 32 i386 x86 swetest:test/swetest32"; do
  set -- $cfg
  src=${5%%:*}
  exe=${5#*:}
  od=$OUT/objprg$2
  mkdir -p $od || exit 1
  clang-cl --target=$3-pc-windows-msvc /nologo /O2 /MT $DEFPRG $INC /I$SRCDIR \
    /c $SRCDIR/$src.c /Fo$od/$src.obj || exit 1
  lld-link /nologo /subsystem:console /machine:$4 /out:$OUT/$exe.exe $od/$src.obj \
    $OUT/swedll$2.lib $(libpath $1) || exit 1
done
# swewin32.exe: Windows program with resources; afxres.h (MFC) is replaced by winres.h;
# /I. for the includes "../swephexp.h" and "../sweodef.h" in swewin.c
od=$OUT/objwin32
mkdir -p $od $OUT/rcinc || exit 1
printf '#include <winres.h>\n#ifndef IDC_STATIC\n#define IDC_STATIC (-1)\n#endif\n' > $OUT/rcinc/afxres.h
clang-cl --target=i386-pc-windows-msvc /nologo /O2 /MT $DEFWIN $INC /I$SRCDIR /I. /Iswewin \
  /c swewin/swewin.c /Fo$od/swewin.obj || exit 1
llvm-rc /nologo /DNDEBUG /I swewin /I $OUT/rcinc /I $XW/sdk/include/um /I $XW/sdk/include/shared \
  /FO $od/swewin.res swewin/swewin.rc || exit 1
lld-link /nologo /subsystem:windows /machine:x86 /manifest:embed /out:$OUT/swewin32.exe \
  $od/swewin.obj $od/swewin.res $OUT/swedll32.lib user32.lib kernel32.lib $(libpath x86) || exit 1
ls -l $OUT/swedll32.dll $OUT/swedll32.lib $OUT/swedll64.dll $OUT/swedll64.lib \
  $OUT/swetest.exe $OUT/swevents.exe $OUT/swewin32.exe $OUT/test/swetest32.exe
