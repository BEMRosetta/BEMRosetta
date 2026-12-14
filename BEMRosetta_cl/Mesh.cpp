// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2020 - 2026, the BEMRosetta author and contributors
#include "BEMRosetta.h"

#define TFILE <BEMRosetta_cl/BEMRosetta_cl.t>
#include <Core/t.h>
	
const UVector<Body::MeshInfo> Body::meshInfo = {
    {Body::WAMIT_GDF,     "Wamit .gdf",      true,   "*.gdf"},
    {Body::WAMIT_GDF2,    "Wamit B-spline .gdf",true,"*.gdf"},
    {Body::WAMIT_CSF,     "Wamit .csf",      true,   "*.csf"},
    {Body::WAMIT_CSF2,    "Wamit B-spline .csf",true,"*.csf"},
    {Body::WAMIT_DAT,     "Wamit .dat",      false,  "*.dat"},
    {Body::NEMOH_DAT,     "Nemoh .dat",      true,   "*.dat"},
    {Body::NEMOHFS_DAT,   "NemohFS .dat",    true,   "*.dat"},
    {Body::NEMOH_PRE,     "Nemoh premesh",   false,  ""},
    {Body::AQWA_DAT,      "AQWA .dat",       true,   "*.dat"},
    {Body::AQWA_LIS,      "AQWA .lis",       false,  "*.lis"},
    {Body::HAMS_PNL,      "HAMS .pnl",       true,   "*.pnl"},
    {Body::STL_BIN,       "Binary .stl",     true,   "*.stl"},
    {Body::STL_TXT,       "Text .stl",       true,   "*.stl"},
    {Body::EDIT,          "Edit",            false,  ""},
    {Body::MSH_TDYN,      "TDyn .msh",       false,  "*.msh"},
    {Body::DIODORE_DAT,   "Diodore .dat",    true,   "*.dat"},
    {Body::HYDROSTAR_HST, "HydroStar .hst",  true,   "*.hst"},
    {Body::ORCA_OWR,      "OrcaWave .owr",   false,  "*.owr"},
    {Body::MIKE21_GRD,    "MIKE21 .grd",     true,   "*.grd"},
    {Body::CAPY_NC,       "Capytaine .nc",   false,  "*.nc"},
    {Body::OBJ,           "Wavefront .obj",  false,  "*.obj"},
    {Body::ORCAFLEX_YML,  "OrcaFlex .yml",   false,  "*.yml"},
    {Body::ORCAWAVE_YML,  "OrcaWave .yml",   false,  "*.yml"},
    {Body::OPENFAST_FST,  "OpenFAST .fst",   false,  "*.fst"},
    {Body::GEOMVIEW_OFF,  "GEOMVIEW .off",   true,   "*.off"},
    {Body::BEM_MESH,      "BEMRosetta .mesh",true,   "*.mesh"},
    {Body::MOORING_MESH,  "Mooring",         false,  "*.out*"},
    {Body::VTK_ASCII,     "VTK ASCII.vtk",   true,   "*.vtk"},
    {Body::VTK_ASCII_4,   "VTK ASCII 4.vtk", true,   "*.vtk"},
    {Body::UNKNOWN,       "Unknown",         false,  "*.*"}
};

int Body::idCount = 0;


String Body::GetMeshExt(bool testCanSave) {
	String ret;
	
	for (int i = 0; i < MESH_FMT::NUMMESH; ++i) {
		if ((!testCanSave || meshInfo[i].canSave) && ret.FindAfter(meshInfo[i].ext) < 0) {
			if (!ret.IsEmpty())
				ret << " ";
			ret << meshInfo[i].ext;		
		}
	}
	return ret;
}
	
void Body::Copy(const Body &msh) {
	dt.Copy(msh.dt);
	cdt.Copy(msh.cdt);
}

void Body::Data::Copy(const Body::Data &msh) {
	projectionPos = clone(msh.projectionPos);
	projectionNeg = clone(msh.projectionNeg);
	
	cgZ0surface = clone(msh.cgZ0surface);
	cb = clone(msh.cb);
	cg = clone(msh.cg);
	cg0 = clone(msh.cg0);
	c0 = clone(msh.c0);
	Vo = msh.Vo;
	
	M = clone(msh.M);
	C = clone(msh.C);
	Aadd = clone(msh.Aadd);
	
	name = msh.name;
	fileName = msh.fileName;
	fileHeader = msh.fileHeader;
	
	mesh = clone(msh.mesh);
	under = clone(msh.under);
	mesh0 = clone(msh.mesh0);
	
	spline = clone(msh.spline);
	spline0 = clone(msh.spline0);
	
	dof = clone(msh.dof);
	boundaries = clone(msh.boundaries);
	
	SetCode(msh.GetCode());
	SetId(msh.GetId());
}

Body::Data::Data(Body::Data &&msh) noexcept {
	projectionPos = pick(msh.projectionPos);
	projectionNeg = pick(msh.projectionNeg);
	
	cgZ0surface = pick(msh.cgZ0surface);
	cb = pick(msh.cb);
	cg = pick(msh.cg);
	cg0 = pick(msh.cg0);
	c0 = pick(msh.c0);
	Vo = msh.Vo;
	
	M = pick(msh.M);
	C = pick(msh.C);
	Aadd = pick(msh.Aadd);
	
	name = msh.name;
	fileName = msh.fileName;
	fileHeader = msh.fileHeader;
	
	mesh = pick(msh.mesh);
	under = pick(msh.under);
	mesh0 = pick(msh.mesh0);
	
	spline = pick(msh.spline);
	spline0 = pick(msh.spline0);
	
	dof = pick(msh.dof);
	boundaries = pick(msh.boundaries);
	
	SetCode(msh.GetCode());
	SetId(msh.GetId());	
}

void Body::ControlData::Copy(const Body::ControlData &msh) {
	controlPointsA = clone(msh.controlPointsA);
	controlPointsB = clone(msh.controlPointsB);
	controlPointsC = clone(msh.controlPointsC);
	controlLoads = clone(msh.controlLoads);
	
	controlPointsA0 = clone(msh.controlPointsA0);
	controlPointsB0 = clone(msh.controlPointsB0);
	controlPointsC0 = clone(msh.controlPointsC0);
	controlLoads0 = clone(msh.controlLoads0);
	damagedBodies = clone(msh.damagedBodies);
}

Body::ControlData::ControlData(Body::ControlData &&msh) noexcept {
	controlPointsA = pick(msh.controlPointsA);
	controlPointsB = pick(msh.controlPointsB);
	controlPointsC = pick(msh.controlPointsC);
	controlLoads = pick(msh.controlLoads);
	
	controlPointsA0 = pick(msh.controlPointsA0);
	controlPointsB0 = pick(msh.controlPointsB0);
	controlPointsC0 = pick(msh.controlPointsC0);
	controlLoads0 = pick(msh.controlLoads0);
	damagedBodies = pick(msh.damagedBodies);	
}

String Body::Load(Body &mesh, String file, double rho, double g, bool cleanPanels, double grid, double eps) {
	bool y0z, x0z;
	return Load(mesh, file, rho, g, cleanPanels, grid, eps, y0z, x0z);
}
	
String Body::Load(Body &mesh, String file, double rho, double g, bool cleanPanels, double grid, double eps, bool &y0z, bool &x0z) {
	UArray<Body> msh;
	String ret = Load(msh, file, rho, g, cleanPanels, grid, eps, y0z, x0z);
	if (!ret.IsEmpty())
		return ret;
	mesh = pick(First(msh));
	return ret;
}
	
String Body::Load(UArray<Body> &mesh, String file, double rho, double g, bool cleanPanels, double grid, double eps) {
	bool y0z, x0z;
	UArray<Body> meshLoaded;

	String ret = Load(meshLoaded, file, rho, g, cleanPanels, grid, eps, y0z, x0z);
	if (!ret.IsEmpty())
		return ret;
	mesh.SetCount(meshLoaded.size());
	// Old c0 and M may be better than new ones
	for (int i = 0; i < mesh.size(); ++i) {
		Body &msh = meshLoaded[i];
		if ((IsNull(msh.dt.c0) || msh.dt.c0 == Value3D(0,0,0)) && !IsNull(mesh[i].dt.c0))
			msh.dt.c0 = pick(mesh[i].dt.c0);
		if ((msh.dt.M.size() < 36 || 
			(msh.dt.M(5,5) == 0)  ||
			(msh.dt.M(4,4) == 0)  ||
			(msh.dt.M(3,3) == 0)) && mesh[i].dt.M.size() == 36) 
			msh.dt.M = pick(mesh[i].dt.M);
		mesh[i] = pick(msh);	
	}
	return ret;
}
	
String Body::Load(UArray<Body> &bodies, String file, double rho, double g, bool cleanPanels, double grid, double eps, 
		bool &y0z, bool &x0z) {
	String ext = ToLower(GetFileExt(file));
	String ret;
	y0z = x0z = false;
	
	bodies.Clear();
	
	if (ext == ".dat") {
		ret = NemohBody::LoadDat(bodies, file, x0z);
		if (!ret.IsEmpty() && !ret.StartsWith(t_("Parsing error: "))) {
			ret = NemohBody::LoadDatFS(bodies, file, x0z);
			if (!ret.IsEmpty() && !ret.StartsWith(t_("Parsing error: "))) {
				ret = SalomeBody::LoadDat(bodies, file);
				if (!ret.IsEmpty() && !ret.StartsWith(t_("Parsing error: "))) {
					ret = WamitBody::Load_dat(bodies, file);
					if (!ret.IsEmpty() && !ret.StartsWith(t_("Parsing error: "))) {
						ret = DiodoreBody::LoadDat(bodies, file);
						if (!ret.IsEmpty() && !ret.StartsWith(t_("Parsing error: "))) { 	
							Hydro hy;
							ret = AQWABody::LoadDat(bodies, hy, file);
							if (!ret.IsEmpty() && !ret.StartsWith(t_("Parsing error: "))) 
								ret = AQWABody::LoadDatANSYSTOAQWA(bodies, hy, file);	
							y0z = hy.dt.symX;
							x0z = hy.dt.symY;
						}
					}
				}
			}
		}
	} else if (ext == ".lis")
		ret = AQWABody::LoadLis(bodies, file, g, y0z, x0z);
	else if (ext == ".yml") {
		OrcaWave orca;
		ret = orca.Load(file);
		if (ret.IsEmpty()) {
			for (const Body &b : orca.dt.msh)
				bodies << pick(b);
			for (const Body &b : orca.dt.lids)
				bodies << pick(b);
			for (const Body &b : orca.dt.css)
				bodies << pick(b);
			if (!orca.dt.standinglid.IsEmpty())
				bodies << pick(orca.dt.standinglid);
			y0z = orca.dt.symX;
			x0z = orca.dt.symY;
		}
	}
#ifdef PLATFORM_WIN32	
	else if (ext == ".owr")
		ret = ORCABody::Load_OWR(bodies, file, g, y0z, x0z);
#endif	
	else if (ext == ".txt") 
		ret = DiodoreBody::LoadDat(bodies, file); 
	else if (ext == ".gdf" || ext == ".idf" || ext == ".csf") 
		ret = WamitBody::Load_gdf(bodies, file, y0z, x0z, g); 
	else if (ext == ".fdf") 
		ret = WamitBody::Load_fdf(bodies, file);
	else if (ext == ".pot" || ext == ".wam")
		ret = WamitBody::Load(bodies, file);	 
	else if (ext == ".pnl") 
		ret = HAMSBody::LoadPnl(bodies, file, y0z, x0z); 
	else if (ext == ".hst") 
		ret = HydrostarBody::LoadHst(bodies, file, y0z, x0z); 
	else if (ext == ".nc") 
		ret = CapyBody::Load_NC(bodies, file, g);
	else if (ext == ".fst") 
		ret = FASTBody::Load_Fst(bodies, file);
	else if (ext == ".out" || ext == ".outb") {
		ret = Bem().fast.Load(file);
		if (!ret.IsEmpty())
			return ret;
		MeshBody::Load_Out(bodies);
	} else if (ext == ".stl") {
		bool isText;
		Body &m = bodies.Add();
		try {
			m.dt.mesh = LoadStl(file, isText, m.dt.fileHeader);
		} catch(Exc e) {
			return std::move(e);
		}
		m.dt.SetCode(isText ? Body::STL_TXT : Body::STL_BIN);
	} else if (ext == ".msh") {
		Body &m = bodies.Add();
		try {
			m.dt.mesh = LoadTDynMsh(file);
		} catch(Exc e) {
			if (e.StartsWith(t_("Parsing error: "))) {
				try {
					m.dt.mesh = LoadGMSH(file);
				} catch(Exc e) {
					return std::move(e);
				}	
			} else
				return std::move(e);
		}
		m.dt.SetCode(Body::MSH_TDYN);
	} else if (ext == ".grd") {
		Body &m = bodies.Add();
		try {
			m.dt.mesh = LoadGRD(file, y0z, x0z);
		} catch(Exc e) {
			return std::move(e);
		}
		m.dt.SetCode(Body::MIKE21_GRD);
	} else if (ext == ".vtk") {
		Body &m = bodies.Add();
		try {
			m.dt.mesh = LoadVTK(file, y0z);
		} catch(Exc e) {
			return std::move(e);
		}
		m.dt.SetCode(Body::VTK_ASCII);
	} else if (ext == ".obj") {
		Body &m = bodies.Add();
		try {
			m.dt.mesh = LoadOBJ(file);
		} catch(Exc e) {
			return std::move(e);
		}
		m.dt.SetCode(Body::OBJ);
	} else if (ext == ".off")
		ret = OffBody::LoadOff(bodies, file);
	else if (ext == ".mesh") {
		Hydro hydro;
		String error = hydro.LoadSerialization(file);
		if (error.IsEmpty() && !hydro.dt.msh.IsEmpty())		// .bemr from Hydro
			bodies.Append(hydro.dt.msh);
		else {
			Body b;
			try {
				b.LoadSerialization(file);					// .bemr from Body
				bodies << b;
			} catch(Exc e) {
				try {
					b.dt.mesh.LoadSerialization(file);		// .bemr from Surface
					bodies << b;
				} catch(Exc e) {	
					return std::move(e);
				}
			}
		}
	} else
		ret = F(t_("Unknown mesh file format '%s'"), GetFileExt(file));	
	
	if (!ret.IsEmpty())
		return ret;
	
	for (Body &m : bodies) {
		//if (IsNull(m.dt.c0))
		//	m.dt.c0 = Value3D(0, 0, 0);
		
		if (m.dt.spline.IsEmpty()) {
			ret = m.dt.mesh.CheckErrors();
			if (!ret.IsEmpty())
				return ret;
		}
		
		m.dt.fileName = file;
		if (m.dt.name.IsEmpty())
			m.dt.name = InitCaps(GetFileTitle(file));
		
		m.dt.mesh.RedirectTriangles();	// Before anything
		
		if (y0z) {
			m.dt.mesh.DeployXSymmetry();
			m.dt.spline.DeployXSymmetry();
		}
		if (x0z) {
			m.dt.mesh.DeployYSymmetry();	
			m.dt.spline.DeployYSymmetry();	
		}
		if (cleanPanels) {
			m.dt.mesh.Heal(true, grid, eps);
			m.dt.spline.Heal(grid, eps);
		}
		m.AfterLoad(rho, g, false, true);
	}
	return String();
}

void Body::SaveAsHy(const Hydro &hy, const UArray<Body> &meshes, const UVector<String> &fileNames, MESH_FMT type, MESH_TYPE meshType, double rho, double g, bool symX, bool symY, 
				int &nNodes, int &nPanels, const UVector<double> &w, const UVector<double> &head, const Body &standinglid, double epsilon, double gap,
				bool irregular, bool autoIrregular, int qtfType, bool getPotentials, double h, int numCores) {
	
	if (irregular && autoIrregular)		// No mesh in the lid if anyway the solver is going to get a lid...
		meshType = UNDERWATER;
					
	if (type == UNKNOWN) {
		String ext = ToLower(GetFileExt(First(fileNames)));
		
		if (ext == ".gdf") 
			type = WAMIT_GDF;
		else if (ext == ".csf") 
			type = WAMIT_CSF;
		else if (ext == ".dat")
			type = NEMOH_DAT;
		else if (ext == ".pnl")
			type = HAMS_PNL;
		else if (ext == ".stl")
			type = STL_TXT;
		else if (ext == ".grd")
			type = MIKE21_GRD;
		else if (ext == ".off")
			type = GEOMVIEW_OFF;
		else if (ext == ".mesh")
			type = BEM_MESH;
		else if (ext == ".hst")
			type = HYDROSTAR_HST;
		else
			throw Exc(F(t_("Conversion to file type '%s' not supported"), First(fileNames)));
	}
	
	UArray<Surface> surfs(meshes.size());
	UArray<SurfaceBSpline> splines(meshes.size());
	nNodes = nPanels = 0;
	
	for (int ib = 0; ib < meshes.size(); ++ib) {
		SurfaceBSpline &spline = splines[ib];
		if (type == WAMIT_GDF2 || type == WAMIT_CSF2) {
			if (meshes[ib].dt.spline.IsEmpty())
				throw Exc(F(t_("Body %d mesh does not include BSpline information to save"), ib+1));
			spline = clone(meshes[ib].dt.spline);
		}
		
		Surface &surf = surfs[ib];
		if (meshType == UNDERWATER) 
			surf = clone(meshes[ib].dt.under);
		else {
			if (type == AQWA_DAT && (!irregular || autoIrregular)) {// Appends dry and wet sides. This way there are no panels between dry and wet side
				surf = clone(meshes[ib].dt.under);	// First the wet
				Surface dry;	
				dry.CutZ(meshes[ib].dt.mesh, 1);
				surf.Append(dry);					// Next the dry
			} else
				surf = clone(meshes[ib].dt.mesh);
		}
		
		if (surf.panels.IsEmpty() && surf.lines.IsEmpty())
			throw Exc(F(t_("Impossible to save %s. No mesh found"), fileNames[ib]));		
		
		if (symX && (type == WAMIT_GDF || type == WAMIT_CSF || type == HAMS_PNL || type == DIODORE_DAT || 
					 type == AQWA_DAT || type == MIKE21_GRD || type == HYDROSTAR_HST)) {
			Surface nsurf;
			nsurf.CutX(surf);
			surf = pick(nsurf);
		}
		if (symX && (type == WAMIT_GDF2 || type == WAMIT_CSF2))
			spline.CutX();
				
		if (symY && (type == WAMIT_GDF || type == WAMIT_CSF || type == NEMOH_DAT || type == NEMOHFS_DAT || type == NEMOH_PRE || 
					 type == HAMS_PNL || type == DIODORE_DAT || type == AQWA_DAT || 
					 type == MIKE21_GRD || type == HYDROSTAR_HST)) {
			Surface nsurf;
			nsurf.CutY(surf);
			surf = pick(nsurf);
		}
		if (symY && (type == WAMIT_GDF2 || type == WAMIT_CSF2))
			spline.CutY();
		
		if (meshType == UNDERWATER && (type == WAMIT_GDF2 || type == WAMIT_CSF2))
			spline.GetHull();
				
		if (meshType == UNDERWATER || symX || symY) {// Some healing before saving
			Surface::RemoveDuplicatedPanels(surf.panels);
			Surface::RemoveDuplicatedPointsAndRenumber(surf.panels, surf.nodes, surf.segments);
			Surface::RemoveDuplicatedPanels(surf.panels);
			Surface::DetectTriBiP(surf.panels);
		}
		if (surf.panels.IsEmpty() && surf.lines.IsEmpty())
			throw Exc(F(t_("Impossible to save body %d mesh. Symmetry has removed a mesh"), ib+1));

		nNodes += surf.nodes.size();
		nPanels += surf.panels.size();
	}
	
	if (type == AQWA_DAT)		
		AQWABody::SaveDat(First(fileNames), meshes, hy, surfs, rho, g, symX, symY, w, head, standinglid, epsilon, gap,
						  irregular, autoIrregular, qtfType, getPotentials, h, numCores);	
	else {
		for (int ib = 0; ib < meshes.size(); ++ib) {
			if (type == WAMIT_GDF) 
				WamitBody::Save_gdf(fileNames[ib], surfs[ib], g, symX, symY, false);
			else if (type == WAMIT_GDF2)
				splines[ib].SaveGdf(fileNames[ib], g, symX, symY, false);
			else if (type == WAMIT_CSF) 
				WamitBody::Save_gdf(fileNames[ib], surfs[ib], g, symX, symY, true);
			else if (type == WAMIT_CSF2)
				splines[ib].SaveGdf(fileNames[ib], g, symX, symY, true);
			else if (type == NEMOH_DAT) 
				NemohBody::SaveDat(meshes, fileNames[ib], surfs[ib], symY, nPanels);
			else if (type == NEMOHFS_DAT) 
				NemohBody::SaveDatFS(fileNames[ib], surfs[ib], symY);
			else if (type == NEMOH_PRE) 
				NemohBody::SavePreBody(fileNames[ib], surfs[ib]);
			else if (type == HAMS_PNL)		
				HAMSBody::SavePnl(fileNames[ib], surfs[ib], symX, symY);	// Only one symmetry is really available
			else if (type == HYDROSTAR_HST)		
				HydrostarBody::SaveHST(fileNames[ib], surfs[ib], symX, symY, standinglid, epsilon);	
			else if (type == DIODORE_DAT) 
				DiodoreBody::SaveDat(fileNames[ib], surfs[ib]);
			else if (type == STL_BIN)		
				SaveStlBin(fileNames[ib], surfs[ib]);
			else if (type == STL_TXT)		
				SaveStlTxt(fileNames[ib], surfs[ib]);
			else if (type == BEM_MESH)		
				meshes[ib].SaveSerialization(fileNames[ib]);
			else if (type == MIKE21_GRD)		
				SaveGRD(fileNames[ib], surfs[ib], g, symX, symY);
			else if (type == VTK_ASCII)		
				SaveVTK(fileNames[ib], surfs[ib], symX, false);
			else if (type == VTK_ASCII_4)		
				SaveVTK(fileNames[ib], surfs[ib], symX, true);
			else if (type == GEOMVIEW_OFF) 
				OffBody::SaveOff(fileNames[ib], surfs[ib]);
			else
				throw Exc(t_("Unknown mesh file type"));
		}
	}
}

void Body::SaveAs(const UArray<Body> &meshes, const UVector<String> &fileNames, MESH_FMT type, MESH_TYPE meshType, double rho, double g, bool symX, bool symY) {
	int nNodes, nPanels;
	UVector<double> w, head;
	Body standinglid;
	double epsilon, gap;
	Hydro hy;
	SaveAsHy(hy, meshes, fileNames, type, meshType, rho, g, symX, symY, nNodes, nPanels, w, head, standinglid, epsilon, gap);
}

void Body::SaveAs(const Body &mesh, String fileName, MESH_FMT type, MESH_TYPE meshType, double rho, double g, bool symX, bool symY, int &nNodes, int &nPanels) {
	UArray<Body> meshes;
	meshes.Add(clone(mesh));
	UVector<String> fileNames;
	fileNames << fileName;
	UVector<double> w, head;
	Body standinglid;
	double epsilon, gap;
	Hydro hy;
	SaveAsHy(hy, meshes, fileNames, type, meshType, rho, g, symX, symY, nNodes, nPanels, w, head, standinglid, epsilon, gap);
}

void Body::SaveAs(const Body &mesh, String fileName, MESH_FMT type, MESH_TYPE meshType, double rho, double g, bool symX, bool symY) {
	int nNodes, nPanels;
	SaveAs(mesh, fileName, type, meshType, rho, g, symX, symY, nNodes, nPanels);
}
	
String Body::Heal(bool basic, double rho, double g, double grid, double eps, Function <bool(String, int pos)> Status) {
	String ret = dt.mesh.Heal(basic, grid, eps, Status);
	if (ret.IsEmpty())
		return ret;
	
	AfterLoad(rho, g, false, false);
	
	return String();
}

void Body::GetBoundary() {
	UVector<UVector<int>> allb = dt.mesh.GetAllBoundaries();
	dt.boundaries.SetCount(allb.size());
	for (int ibo = 0; ibo < allb.size(); ++ibo) {
		dt.boundaries[ibo].Reserve(allb[ibo].size()+1);
		for (int i = 0; i < allb[ibo].size(); ++i) 
			dt.boundaries[ibo] << dt.mesh.nodes[allb[ibo][i]];
		dt.boundaries[ibo] << dt.mesh.nodes[allb[ibo][0]];
	}
}

void Body::RemovePanels(const UVector<int> &panels, double rho, double g) {
	dt.mesh.RemovePanels2(panels);
	
	AfterLoad(rho, g, false, false);
}

void Body::Orient() {
	dt.mesh.Orient();
}

void Body::Append(const Surface &orig, double rho, double g) {
	dt.mesh.Append(orig);
	
	AfterLoad(rho, g, false, false, true, true);
}

void Body::Reset(double rho, double g) {
	dt.mesh = clone(dt.mesh0);
	dt.spline = clone(dt.spline0);
	dt.cg = clone(dt.cg0);
	cdt.controlPointsA = clone(cdt.controlPointsA0);
	cdt.controlPointsB = clone(cdt.controlPointsB0);
	cdt.controlPointsC = clone(cdt.controlPointsC0);
	cdt.controlLoads = clone(cdt.controlLoads0);
	
	for (Body *b : cdt.damagedBodies)
		if (b->IsValid())
			b->Reset(rho, g);
		
	AfterLoad(rho, g, false, false);
}

void Body::SetT0(double rho, double g) {
	dt.mesh0 = clone(dt.mesh);
	dt.spline0 = clone(dt.spline);
	dt.cg0 = clone(dt.cg);
	cdt.controlPointsA0 = clone(cdt.controlPointsA);
	cdt.controlPointsB0 = clone(cdt.controlPointsB);
	cdt.controlPointsC0 = clone(cdt.controlPointsC);
	cdt.controlLoads0 = clone(cdt.controlLoads);
	
	for (Body *b : cdt.damagedBodies)
		if (b->IsValid())
			b->SetT0(rho, g);
		
	AfterLoad(rho, g, false, false);
}
	
void Body::AfterLoad(double rho, double g, bool onlyCG, bool isFirstTime, bool massBuoy, bool reZero) {
	if (isFirstTime) 
		IncrementIdCount();
	
	if (!dt.spline.IsEmpty())
		dt.spline.Tessellate(10, 10, dt.mesh);
		
	if (dt.mesh.IsEmpty()) {
		if (!dt.mesh.lines.IsEmpty())
			dt.mesh.GetEnvelope();
		return;
	}
	if (!onlyCG) {
		dt.mesh.GetPanelParams();
		dt.mesh.GetEnvelope();
		dt.mesh.GetArea();
		dt.mesh.GetVolume();
		
		dt.under.CutZ(dt.mesh, -1);
		dt.under.GetPanelParams();
		dt.projectionPos.x = dt.under.GetAreaXProjection(true, false);
		dt.projectionNeg.x = dt.under.GetAreaXProjection(false, true);
		dt.projectionPos.y = dt.under.GetAreaYProjection(true, false);
		dt.projectionNeg.y = dt.under.GetAreaYProjection(false, true);
		dt.projectionPos.z = dt.under.GetAreaZProjection(true, false);
		dt.projectionNeg.z = dt.under.GetAreaZProjection(false, true);
		dt.cgZ0surface = dt.under.GetAreaZProjectionCG();
		dt.under.GetArea();
		dt.under.GetVolume();
		
		//if (dt.M.size() != 36)
		//	dt.M = MatrixXd::Zero(6,6);
		//if (GetMass() == 0 && !IsNull(rho))
		//	SetMass(dt.under.volume*rho);
		dt.cb = dt.under.GetCentreOfBuoyancy();
		if (IsNull(dt.Vo))
			dt.Vo = dt.under.volume;
	}
	
	if (isFirstTime || reZero) {
		dt.mesh0 = clone(dt.mesh);
		dt.spline0 = clone(dt.spline);
		dt.cg0 = clone(dt.cg);
		cdt.controlPointsA0 = clone(cdt.controlPointsA);
		cdt.controlPointsB0 = clone(cdt.controlPointsB);
		cdt.controlPointsC0 = clone(cdt.controlPointsC);
		cdt.controlLoads0 = clone(cdt.controlLoads);
	}
	if (/*!onlyCG && */!IsNull(rho) && !IsNull(g) && !IsNull(dt.cg) && !IsNull(dt.cb) && !IsNull(dt.c0))
		dt.under.GetHydrostaticStiffness(dt.C, dt.c0, dt.cg, dt.cb, rho, g, GetMass(), massBuoy);
	
	if (IsNull(dt.c0))
		dt.c0 = Value3D(0, 0, 0);
	
	for (Body *b : cdt.damagedBodies)
		if (b->IsValid())
			b->AfterLoad(rho, g, onlyCG,isFirstTime, massBuoy, reZero);
}

void Body::Report(double rho) const {
	BEM::Print("\n\n" + F(t_("Body file '%s'"), dt.fileName));
	
	BEM::Print(F("\n") + F(t_("Limits [m] (%f - %f, %f - %f, %f - %f)"), 
			dt.mesh.env.minX, dt.mesh.env.maxX, dt.mesh.env.minY, dt.mesh.env.maxY, dt.mesh.env.minZ, dt.mesh.env.maxZ));
	BEM::Print(F("\n") + F(t_("Water-plane area. Surface projection Z-axis [m2] %f - %f = %f"), -dt.projectionPos.z, dt.projectionNeg.z, dt.projectionPos.z + dt.projectionNeg.z));
	BEM::Print(F("\n") + F(t_("Surface projection X-axis [m2] %f - %f = %f"), -dt.projectionPos.x, dt.projectionNeg.x, dt.projectionPos.x + dt.projectionNeg.x));
	BEM::Print(F("\n") + F(t_("Surface projection Y-axis [m2] %f - %f = %f"), -dt.projectionPos.y, dt.projectionNeg.y, dt.projectionPos.y + dt.projectionNeg.y));
	BEM::Print(F("\n") + F(t_("Surface [m2] %f"), dt.mesh.surface));
	BEM::Print(F("\n") + F(t_("Volume [m³] %f"), dt.mesh.volume));
	BEM::Print(F("\n") + F(t_("Underwater surface [m2] %f"), dt.under.surface));
	BEM::Print(F("\n") + F(t_("Underwater volume [m³] %f"), dt.under.volume));
	BEM::Print(F("\n") + F(t_("Displacement [tm] %f"), dt.under.volume*rho/1000));
	BEM::Print(F("\n") + F(t_("Centre of buoyancy [m] (%f, %f, %f)"), dt.cb.x, dt.cb.y, dt.cb.z));
	Value3D cv = dt.mesh.GetCentreOfBuoyancy();
	BEM::Print(F("\n") + F(t_("Volume centroid [m] (%f, %f, %f)"), cv.x, cv.y, cv.z));
	Value3D cs = dt.mesh.GetCentreOfGravity_Surface();
	BEM::Print(F("\n") + F(t_("Surface centroid [m] (%f, %f, %f)"), cs.x, cs.y, cs.z));
	
	BEM::Print(F("\n") + F(t_("Loaded %d panels and %d nodes"), dt.mesh.panels.size(), dt.mesh.nodes.size()));
}

bool Body::IsSymmetricX() {
	if (IsNull(dt.mesh.env.maxX) || IsNull(dt.mesh.env.minX) || IsNull(dt.cb))
		return false;
	return abs(dt.cb.x)/abs(dt.mesh.env.maxX - dt.mesh.env.minX) < 0.001 && abs(dt.mesh.env.maxX + dt.mesh.env.minX) < 0.001;
}

bool Body::IsSymmetricY() {
	if (IsNull(dt.mesh.env.maxX) || IsNull(dt.mesh.env.minX) || IsNull(dt.cb))
		return false;
	return abs(dt.cb.y)/abs(dt.mesh.env.maxY - dt.mesh.env.minY) < 0.001 && abs(dt.mesh.env.maxY + dt.mesh.env.minY) < 0.001;
}

double Body::GMroll(double rho, double g) const {
	if (!IsNum(rho) || !IsNum(g) || dt.under.volume == 0 || dt.C.size() == 0)
		return Null;
	return dt.C(3, 3)/(rho*g*dt.under.volume);
}

double Body::GMpitch(double rho, double g) const {
	if (!IsNum(rho) || !IsNum(g) || dt.under.volume == 0 || dt.C.size() == 0)
		return Null;
	return dt.C(4, 4)/(rho*g*dt.under.volume);
}
		
void Body::GZ(double from, double to, double delta, double angleCalc, double rho, double g,
  double tolerance, UVector<double> &dataangle, UVector<double> &datagz, String &error) {
	UVector<double> dataMoment, vol, disp, wett, wplane, draft;
	UVector<Value3D> dcb, dcg;
	UArray<UVector<double>> zA, zB, zC;
	GZ(from, to, delta, angleCalc, rho, g, tolerance, Null, dataangle, datagz, dataMoment, 
		vol, disp, wett, wplane, draft, dcb, dcg, error, zA, zB, zC);
}

void Body::GZ(double from, double to, double delta, double angleCalc, double rho, double g, double tolerance,
	Function <bool(String, int pos)> Status, 
	UVector<double> &dataangle, UVector<double> &datagz, UVector<double> &dataMoment,
	UVector<double> &vol, UVector<double> &disp, UVector<double> &wett, UVector<double> &wplane,
	UVector<double> &draft, UVector<Value3D> &dcb, UVector<Value3D> &dcg, String &error, 
	UArray<UVector<double>> &zA, UArray<UVector<double>> &zB, UArray<UVector<double>> &zC) {
	
	if (GetMass() == 0)
		throw Exc(t_("Problem obtaining GZ. Mass is zero"));
	
	dataangle.Clear();
	datagz.Clear();
	dataMoment.Clear();
	vol.Clear();
	disp.Clear();
	wett.Clear();
	wplane.Clear();
	draft.Clear();
	dcb.Clear();
	dcg.Clear();
	zA.Clear();
	zB.Clear();
	zC.Clear();
	
	Body base0 = clone(*this);

	base0.Rotate(0, 0, ToRad(angleCalc), dt.c0.x, dt.c0.y, dt.c0.z);
	
	zA.SetCount(cdt.controlPointsA.size());
	zB.SetCount(cdt.controlPointsB.size());
	zC.SetCount(cdt.controlPointsC.size());
	
	double dz = 0.1;
	for (double angle = from; angle <= to; angle += delta) {
		double progress =  to == from ? 1 : (angle - from)/(to - from);
		if (Status && !Status("", int(100*progress)))
			throw Exc(t_("Cancelled by the user"));
				
		Body base = clone(base0);
		UArray<Body> damaged;	// Handles a copy of the damaged bodies
		base.cloneDamaged(damaged);
			
		base.Rotate(0, ToRad(angle), 0, dt.c0.x, dt.c0.y, dt.c0.z);
		
		Value3D ccb;
		double allvol;
		if (!base.TranslateArchimede(rho, tolerance, dz, ccb, allvol)) {
			//throw Exc(t_("Problem obtaining GZ"));
		
		//if (uunder.VolumeMatch(tolerance, tolerance) < 0) {
			if (!error.IsEmpty())
				error << "\n";
			error << F("Around %.2f, angle %.2f", angleCalc, angle);
			
			dataangle << angle;
			datagz << Null;
			dataMoment << Null;
			vol << Null;
			disp << Null;
			wett << Null;
			wplane << Null;
			draft << Null;
			dcb << Null;
			dcg << base.dt.cg;
			for (auto &z : zA)
				z << Null;
			for (auto &z : zB)
				z << Null;
			for (auto &z : zC)
				z << Null;
		} else {
			//Value3D ccb = uunder.GetCentreOfBuoyancy();
			Force6D fcb = Force6D::Zero();//Surface::GetHydrostaticForceCB(dt.c0, ccb, uunder.volume, rho, g);
			fcb.Add(Vector3D(0, 0, allvol*rho*g), ccb, dt.c0);
			
			Force6D fcg = Surface::GetMassForce(dt.c0, base.dt.cg, GetMass(), g);
			if (IsNull(fcg))
				return;
			for (const auto &d : base.cdt.controlLoads)
				fcg += Surface::GetMassForce(dt.c0, d.p, d.mass, g);
			
			double moment = -(fcg.r.y + fcb.r.y);
			double gz = moment/GetMass_all()/g;
			
			dataangle << angle;
			datagz << gz;
			dataMoment << moment;
			vol << allvol;
			disp << allvol*rho;
			wett << base.dt.under.GetArea();
			wplane << base.dt.under.GetWaterPlaneArea();
			draft << base.dt.under.GetEnvelope().minZ;
			dcb << ccb;
			dcg << base.GetCG_all();
			for (int i = 0; i < zA.size(); ++i)
				zA[i] << base.cdt.controlPointsA[i].p.z;
			for (int i = 0; i < zB.size(); ++i)
				zB[i] << base.cdt.controlPointsB[i].p.z;
			for (int i = 0; i < zC.size(); ++i)
				zC[i] << base.cdt.controlPointsC[i].p.z;
		}
	}	
}

void Body::Move(double dx, double dy, double dz, double ax, double ay, double az, double rho, double g, bool setnewzero) {
	dt.mesh = clone(dt.mesh0);
	dt.mesh.TransRot(dx, dy, dz, ax, ay, az, dt.c0.x, dt.c0.y, dt.c0.z);
	
	dt.spline = clone(dt.spline0);
	dt.spline.TransRot(Value3D(dx, dy, dz), Value3D(ax, ay, az), Value3D(dt.c0.x, dt.c0.y, dt.c0.z));
	
	if (!IsNull(dt.cg0))
		dt.cg = clone(dt.cg0);
	if (!IsNull(dt.cg))
		dt.cg.TransRot(dx, dy, dz, ax, ay, az, dt.c0.x, dt.c0.y, dt.c0.z);
	
	for (auto &d : cdt.controlPointsA)
		d.p.TransRot(dx, dy, dz, ax, ay, az, dt.c0.x, dt.c0.y, dt.c0.z);
	for (auto &d : cdt.controlPointsB)
		d.p.TransRot(dx, dy, dz, ax, ay, az, dt.c0.x, dt.c0.y, dt.c0.z);
	for (auto &d : cdt.controlPointsC)
		d.p.TransRot(dx, dy, dz, ax, ay, az, dt.c0.x, dt.c0.y, dt.c0.z);
	for (auto &d : cdt.controlLoads)
		d.p.TransRot(dx, dy, dz, ax, ay, az, dt.c0.x, dt.c0.y, dt.c0.z);
	
	AfterLoad(rho, g, false, setnewzero);	
}

void Body::Move(const double *pos, double rho, double g, bool setnewzero) {
	Move(pos[0], pos[1], pos[2], pos[3], pos[4], pos[5], rho, g, setnewzero);	
}

void Body::Move(const float *pos, double rho, double g, bool setnewzero) {
	Move(pos[0], pos[1], pos[2], pos[3], pos[4], pos[5], rho, g, setnewzero);	
}

void Body::SetMass(double m) {
	if (dt.M.size() != 36)
		dt.M = MatrixXd::Zero(6,6);	
	double oldm = dt.M(0,0);
	if (oldm != 0) {
		double factor = m/oldm;
		dt.M.array() *= factor;
	} else
		dt.M(0,0) = dt.M(1,1) = dt.M(2,2) = m;
}

void Body::Translate(double dx, double dy, double dz) {
	dt.mesh.Translate(dx, dy, dz);
	dt.spline.Translate(Value3D(dx, dy, dz));
	if (!IsNull(dt.cg))
		dt.cg.Translate(dx, dy, dz);
	for (auto &d : cdt.controlPointsA)
		d.p.Translate(dx, dy, dz);
	for (auto &d : cdt.controlPointsB)
		d.p.Translate(dx, dy, dz);
	for (auto &d : cdt.controlPointsC)
		d.p.Translate(dx, dy, dz);
	for (auto &d : cdt.controlLoads)
		d.p.Translate(dx, dy, dz);
	for (Body *b : cdt.damagedBodies)
		if (b->IsValid())
			b->Translate(dx, dy, dz);
}

void Body::Rotate(double a_x, double a_y, double a_z, double c_x, double c_y, double c_z) {
	dt.mesh.Rotate(a_x, a_y, a_z, c_x, c_y, c_z);
	dt.spline.Rotate(Value3D(a_x, a_y, a_z), Value3D(c_x, c_y, c_z));
	if (!IsNull(dt.cg))
		dt.cg.Rotate(a_x, a_y, a_z, c_x, c_y, c_z);
	for (auto &d : cdt.controlPointsA)
		d.p.Rotate(a_x, a_y, a_z, c_x, c_y, c_z);
	for (auto &d : cdt.controlPointsB)
		d.p.Rotate(a_x, a_y, a_z, c_x, c_y, c_z);
	for (auto &d : cdt.controlPointsC)
		d.p.Rotate(a_x, a_y, a_z, c_x, c_y, c_z);
	for (auto &d : cdt.controlLoads)
		d.p.Rotate(a_x, a_y, a_z, c_x, c_y, c_z);
	for (Body *b : cdt.damagedBodies)
		if (b->IsValid())
			b->Rotate(a_x, a_y, a_z, c_x, c_y, c_z);
}	

bool Body::TranslateArchimede(double rho, double tolerance, double &dz) {
	Value3D cb;
	double allvol;
	return TranslateArchimede(rho, tolerance, dz, cb, allvol);
}

bool Body::TranslateArchimede(double rho, double tolerance, double &dz, Value3D &cb, double &allvol) {
	UVector<Surface *> damaged;
	for (Body *b : cdt.damagedBodies)
		if (b->IsValid())
			damaged << &(b->dt.mesh);
	
	if (!dt.mesh.TranslateArchimede(GetMass_all(), rho, Bem().volError/100., damaged, tolerance, dz, cb, allvol))
		return false;
	if (!IsNull(dt.cg))
		dt.cg.Translate(0, 0, dz);
	for (auto &d : cdt.controlPointsA)
		d.p.Translate(0, 0, dz);
	for (auto &d : cdt.controlPointsB)
		d.p.Translate(0, 0, dz);
	for (auto &d : cdt.controlPointsC)
		d.p.Translate(0, 0, dz);
	for (auto &d : cdt.controlLoads)
		d.p.Translate(0, 0, dz);
	for (auto &b : cdt.damagedBodies)
		if (b->IsValid())
			b->Translate(0, 0, dz);
	return true;
}

void Body::PCA(double &yaw) {
	//Value3D ax1, ax2, ax3;
	//dt.mesh.PrincipalComponents(ax1, ax2, ax3);
	//yaw = -atan(abs(ax1.y/ax1.x));
	
	yaw = dt.mesh.YawMainAxis();
	
	Rotate(0, 0, yaw, dt.c0.x, dt.c0.y, dt.c0.z);		// Adjusts the yaw error
}
	
bool Body::Archimede(double rho, double g, double tolerance, double &roll, double &pitch, double &dz) {
	Value3D cb_dmg;
	double resroll, respitch;
	Force6D fcg, fcb;
	double vol_dmg;
	
	auto Residual = [&](double roll, double pitch, double &resroll, double &respitch) {
		Body base = clone(*this);		// Handles a copy of the body
		UArray<Body> damaged;	// Handles a copy of the damaged bodies
		base.cloneDamaged(damaged);
		
		base.Rotate(roll, pitch, 0, dt.c0.x, dt.c0.y, dt.c0.z);
		base.TranslateArchimede(rho, tolerance, dz, cb_dmg, vol_dmg);	// All volumes are included
		
		UVector<Value3D> cgs;											// All loads are included
		UVector<double> masses;
		cgs << base.dt.cg;
		masses << base.GetMass();
		for (ControlData::ControlLoad &c : cdt.controlLoads) {
			if (c.loaded) {
				cgs << c.p;
				masses << c.mass;
			}
		}
		fcg = Surface::GetMassForce(base.dt.c0, cgs, masses, g);
		fcb = Surface::GetHydrostaticForceCB(base.dt.c0, cb_dmg, vol_dmg, rho, g);
	
		resroll  = fcb.r.x + fcg.r.x;		// ∑ Froll = 0	
		respitch = fcb.r.y + fcg.r.y;		// ∑ Fpitch = 0	
	};
	
	// First, vessel is put into the water
	roll = pitch = 0;
	Residual(roll, pitch, resroll, respitch);
	
	// First delta is a fraction of the angle between cg and cb
	Value3D delta_cbcg = GetCG_all() - cb_dmg;
	
	double droll  = 0.25*abs(M_PI/2 - abs(atan2(delta_cbcg.z, delta_cbcg.y)));
	if (Sign(droll) != Sign(resroll))
		droll = -droll;
	double dpitch = 0.25*abs(M_PI/2 - abs(atan2(delta_cbcg.z, delta_cbcg.x)));
	if (Sign(dpitch) != Sign(respitch))
		dpitch = -dpitch;
	
	// Iterate rotating around cg	
	int nIter = 0;	
	int maxIter = 500;
	for (; nIter < maxIter; ++nIter) {
		if (abs(droll) < M_PI/1000000 && abs(dpitch) < M_PI/1000000) 		// > 0.00018 deg
			break;
		
		roll += droll;
		pitch += dpitch;
		
		BEM().Print(F("Archimede roll: %f %f %.0f pitch: %f %f %.0f", roll, droll, resroll, pitch, dpitch, respitch));
		
		double nresroll, nrespitch;
		Residual(roll, pitch, nresroll, nrespitch);
		
		if (Sign(resroll) != Sign(nresroll)) 	// We have crossed a zero
			droll /= 2;								// Change the sign reducing the delta
		resroll = nresroll;
		if (Sign(droll) != Sign(resroll))
			droll = -droll;
		
		if (Sign(respitch) != Sign(nrespitch)) 
			dpitch /= 2;				
		respitch = nrespitch;
		if (Sign(dpitch) != Sign(respitch))
			dpitch = -dpitch;
	}
		
	BEM().Print(F("Archimede NumIter: %d", nIter));
	
	if (nIter >= maxIter)
		return false;
	
	Rotate(roll, pitch, 0, dt.c0.x, dt.c0.y, dt.c0.z);	// Moves just the necessary
	TranslateArchimede(rho, tolerance, dz);
	Value3D delta = dt.cg0 - dt.cg;
	Translate(delta.x, delta.y, 0);
	
	return true;
}

double Body::GetMass_all() const	{
	double mass = GetMass();
	for (const auto &d : cdt.controlLoads)
		if (d.loaded && !IsNull(d.mass)) 
			mass += d.mass;
			
	return mass;
}

Value3D Body::GetCG_all() const {
	double mass = GetMass();
	Value3D cg = dt.cg*mass;
	for (const auto &d : cdt.controlLoads) {
		if (d.loaded && !IsNull(d.p) && !IsNull(d.mass)) {
			cg.x += d.mass*d.p.x;
			cg.y += d.mass*d.p.y;
			cg.z += d.mass*d.p.z;
			mass += d.mass;
		}
	}
	cg /= mass;	

	return cg;		
}

Value3D Body::GetCB_all() const {
	double allvol = dt.under.volume;
	Value3D cb = dt.under.GetCentreOfBuoyancy()*dt.under.volume;
	for (Body *pb : cdt.damagedBodies) {
		const Body &b = *pb;
		if (b.dt.under.VolumeMatch(Bem().volError, Bem().volError) < 0)
			return Null;
		double vv = b.dt.under.volume;
		if (vv > 0) {
			Value3D ccb = b.dt.under.GetCentreOfBuoyancy();
			cb -= ccb*vv;
			allvol -= vv;
		}
	}
	if (allvol <= 0)
		return Null;
	
	cb /= allvol;
	return cb;
}
	
void Body::Jsonize(JsonIO &json) {
	int icode;
	UArray<MatrixXd> oldA, oldB, oldKirf;
	if (json.IsStoring()) 
		icode = dt.GetCode();
	
	json
		("code", icode)
		("projectionPos", dt.projectionPos)
		("projectionNeg", dt.projectionNeg)
		("cgZ0surface", dt.cgZ0surface)
		("cb", dt.cb)
		("cg", dt.cg)
		("cg0", dt.cg0)
		("c0", dt.c0)
		("cb", dt.cb)
		("Vo", dt.Vo)
		("M", dt.M)
		("C", dt.C)
		("Aadd", dt.Aadd)
		("name", dt.name)
		("fileName", dt.fileName)
		("fileHeader", dt.fileHeader)
		("mesh", dt.mesh)
		("under", dt.under)
		("mesh0", dt.mesh0)
		("ControlData", cdt)
		("spline", dt.spline)
		("spline0", dt.spline0)
	;
	if(json.IsLoading()) 
		dt.SetCode(static_cast<Body::MESH_FMT>(icode));
}

void Body::LoadSerialization(String fileName) {
	if (!FileExists(fileName))
		throw Exc(F("File '%s' does not exist", fileName));
		
	String error = LoadFromJsonError(*this, LoadFile(fileName));
	if (!error.IsEmpty()) 
		throw Exc(error);
}

void Body::SaveSerialization(String fileName) const {
	if (!StoreAsJsonFile(*this, fileName, false))
		throw Exc(F(t_("Impossible to save file '%s'"), fileName));
}
	