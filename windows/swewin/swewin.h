/* Copyright (C) 1997 - 2026 Astrodienst AG, Switzerland.  All rights reserved.

  License conditions
  ------------------

  This file is part of Swiss Ephemeris.

  Swiss Ephemeris is distributed with NO WARRANTY OF ANY KIND.  No author
  or distributor accepts any responsibility for the consequences of using it,
  or for whether it serves any particular purpose or works at all, unless he
  or she says so in writing.  

  Swiss Ephemeris is made available by its authors under a dual licensing
  system. The software developer, who uses any part of Swiss Ephemeris
  in his or her software, must choose between one of the two license models,
  which are
  a) GNU Affero General Public License (AGPL)
  b) Swiss Ephemeris Professional License

  The choice must be made before the software developer distributes software
  containing parts of Swiss Ephemeris to others, and before any public
  service using the developed software is activated.

  If the developer choses the AGPL software license, he or she must fulfill
  the conditions of that license, which includes the obligation to place his
  or her whole software project under the AGPL or a compatible license.
  See https://www.gnu.org/licenses/agpl-3.0.html

  If the developer choses the Swiss Ephemeris Professional license,
  he must follow the instructions as found in http://www.astro.com/swisseph/ 
  and purchase the Swiss Ephemeris Professional Edition from Astrodienst
  and sign the corresponding license contract.

  The License grants you the right to use, copy, modify and redistribute
  Swiss Ephemeris, but only under certain conditions described in the License.
  Among other things, the License requires that the copyright notices and
  this notice be preserved on all copies.

  Authors of the Swiss Ephemeris: Dieter Koch and Alois Treindl

  The authors of Swiss Ephemeris have no control or influence over any of
  the derived works, i.e. over software or services created by other
  programmers which use Swiss Ephemeris functions.

  The names of the authors or of the copyright holder (Astrodienst) must not
  be used for promoting any software, product or service which uses or contains
  the Swiss Ephemeris. This copyright notice is the ONLY place where the
  names of the authors can legally appear, except in cases where they have
  given special permission in writing.

  The trademarks 'Swiss Ephemeris' and 'Swiss Ephemeris inside' may be used
  for promoting such software, products or services.
*/
/* #include "watc1632.h" replaced by directly encluding it below */
#ifdef __NT__
#define GET_HINST( hwnd )		(HINSTANCE)GetWindowLong( hwnd, GWL_HINSTANCE );
#define GET_WM_COMMAND_CMD(wp, lp)      HIWORD(wp)
#define GET_WM_COMMAND_HWND(wp, lp)     (HWND)(lp)
#define GET_WM_COMMAND_MPS(id, hwnd, cmd) (UINT)MAKELONG(id, cmd), (LONG)(hwnd)
#define GET_WM_VSCROLL_POS( wp, lp )	HIWORD(wp)
#define GET_WM_VSCROLL_HWND( wp, lp )	(HWND)(lp)
#define GET_WM_VSCROLL_CODE( wp, lp )	LOWORD(wp)
#define GET_WM_HSCROLL_POS( wp, lp )	HIWORD(wp)
#define GET_WM_HSCROLL_HWND( wp, lp )	(HWND)(lp)
#define GET_WM_HSCROLL_CODE( wp, lp )	LOWORD(wp)
#define GET_CURSOR( hwnd )		GetWindowLong( hwnd, GCL_HCURSOR )
#define MAKE_POINT( pt, lp )		pt.x = (long)(short)LOWORD( lp ); \
					pt.y = (long)(short)HIWORD( lp ) 
#define MK_FP32(x)			(x)
#define MK_LOCAL32(a) 			((void far *) a)
#define PASS_WORD_AS_POINTER(i) 	((LPSTR)(WORD)(i))
#define AllocAlias16(a) 		((DWORD)(LPSTR)(a))
#define FreeAlias16(a)
#else
#define GET_HINST( hwnd )		(HINSTANCE)GetWindowWord( hwnd, GWW_HINSTANCE );
#define GET_WM_COMMAND_CMD(wp, lp)      HIWORD(lp)
#define GET_WM_COMMAND_HWND(wp, lp)     (HWND)LOWORD(lp)
#define GET_WM_COMMAND_MPS(id, hwnd, cmd) (UINT)(id), MAKELONG(hwnd, cmd)
#define GET_WM_VSCROLL_POS( wp, lp )	LOWORD(lp)
#define GET_WM_VSCROLL_HWND( wp, lp )	HIWORD(lp)
#define GET_WM_VSCROLL_CODE( wp, lp )	(wp)
#define GET_WM_HSCROLL_POS( wp, lp )	LOWORD(lp)
#define GET_WM_HSCROLL_HWND( wp, lp )	HIWORD(lp)
#define GET_WM_HSCROLL_CODE( wp, lp )	(wp)
#define GET_CURSOR( hwnd )		GetWindowWord( hwnd, GCW_HCURSOR )
#define MAKE_POINT( pt, lp )		pt = MAKEPOINT( lp )
#endif
/* end of included watc.. file */
#ifdef __WINDOWS_386__
#define _EXPORT
#else
#define _EXPORT __export
#endif

