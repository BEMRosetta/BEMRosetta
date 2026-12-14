// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2020 - 2026, the BEMRosetta author and contributors
#include <CtrlLib/CtrlLib.h>
#include <Controls4U/Controls4U.h>
#include <Controls4U/SheetCtrl.h>
#include <ScatterCtrl/ScatterCtrl.h>
#include <SurfaceCanvas/SurfaceCanvas.h>
#include <RasterPlayer/RasterPlayer.h>
#include <TabBar/TabBar.h>
#include <DropGrid/DropGrid.h>

#include <BEMRosetta_cl/BEMRosetta.h>

using namespace Upp;


#include "main.h"

void InitGrid(SheetCtrl &sheet, int Nb) {
	sheet.Reset();
	sheet.ShowRowHeader(true);
	for (int idof = 0; idof < 6*Nb; ++idof)
		sheet.AddColumn((Nb == 1 ? "" : FormatInt(idof/6+1) + " ") + InitCaps(BEM::StrDOF(idof%6)), 50).SetColFormat("%.5g");
	for (int idof = 0; idof < 6; ++idof)
		sheet.AddRow(InitCaps(BEM::StrDOF(idof)));
	sheet.AutoSizeRowHeader();
	sheet.FitColumns(6);
}
