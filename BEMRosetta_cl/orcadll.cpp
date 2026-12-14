// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2020 - 2023, the BEMRosetta author and contributors
#include "BEMRosetta.h"
#include "BEMRosetta_int.h"
#include "FastOut.h"
#include <Eigen/MultiDimMatrix.h>
#ifdef PLATFORM_WIN32
#include "orcadll.h"

int Orca::deltaLogSimulation = 10;
UVector<int> Orca::objTypes;
UVector<String> Orca::objNames;
UVector<THHANDLE> Orca::objHandles;
int Orca::actualBlade;
UVector<int> Orca::varIDs, Orca::varBlades;
UVector<String> Orca::varNames, Orca::varFullNames, Orca::varUnits;

VectorMap<int, String> Orca::state = {
	{msReset, "Reset"},
	{msCalculatingStatics, "Calculating Statics"},
	{msInStaticState, "In Static State"},
	{msRunningSimulation, "Running Simulation"},
	{msSimulationStopped, "Simulation finished OK"},
	{msSimulationStoppedUnstable, "Simulation Stopped Unstable"}
};

VectorMap<int, String> Orca::objectTypes = {
	{otNull, "Null"},
	{otGeneral, "General"},
	{otEnvironment, "Environment"},
	{otVessel, "Vessel"},
	{otLine, "Line"},
	{ot6DBuoy, "6DBuoy"},
	{ot3DBuoy, "3DBuoy"},
	{otWinch, "Winch"},
	{otLink , "Link"},
	{otShape , "Shape"},
	{otConstraint, "Constraint"},
	{otTurbine, "Turbine"},
	{otDragChain, "DragChain"},
	{otLineType, "LineType"},
	{otClumpType, "ClumpType"},
	{otWingType, "WingType"},
	{otVesselType, "VesselType"},
	{otDragChainType, "DragChainType"},
	{otFlexJointType, "FlexJointType"},
	{otStiffenerType, "StiffenerType"},
	{otFlexJoint, "FlexJoint"},
	{otAttachedBuoy, "AttachedBuoy"},
	{otFrictionCoefficients, "FrictionCoefficients"},
	{otSolidFrictionCoefficients, "FrictionCoefficients"},
	{otRayleighDampingCoefficients, "RayleighDampingCoefficients"},
	{otWakeModel, "WakeModel"},
	{otPyModel, "PyModel"},
	{otLineContact, "LineContact"},
	{otCodeChecks, "CodeChecks"},
	{otShear7Data, "Shear7Data"},
	{otVIVAData, "VIVAData"},
	{otSupportType, "SupportType"},
	{otMorisonElementType, "MorisonElementType"},
	{otExpansionTable, "ExpansionTable"},
	{otBrowserGroup, "BrowserGroup"},
	{otMultiBodyGroup, "MultiBodyGroup"},
    {otMultipleObjects, "MultipleObjects"},
    {otDragCoefficient, "DragCoefficient"},
    {otAxialStiffness, "AxialStiffness"},
    {otBendingStiffness, "BendingStiffness"},
    {otBendingConnectionStiffness, "BendingConnectionStiffness"},
    {otWingOrientation, "WingOrientation"},
    {otKinematicViscosity, "KinematicViscosity"},
    {otFluidTemperature, "FluidTemperature"},
    {otCurrentSpeed, "CurrentSpeed"},
    {otCurrentDirection, "CurrentDirection"},
    {otExternalFunction, "ExternalFunction"},
    {otHorizontalVariationFactor, "HorizontalVariationFactor"},
    {otLoadForce, "LoadForce"},
    {otLoadMoment, "LoadMoment"},
    {otExpansionFactor, "ExpansionFactor"},
    {otPayoutRate, "PayoutRate"},
    {otWinchPayoutRate, "PayoutRate"},
    {otWinchTension, "WinchTension"},
    {otVerticalVariationFactor, "VerticalVariationFactor"},
    {otTorsionalStiffness, "TorsionalStiffness"},
    {otMinimumBendRadius, "MinimumBendRadius"},
    {otLiftCoefficient, "LiftCoefficient"},
    {otLiftCloseToSeabed, "LiftCloseToSeabed"},
    {otDragCloseToSeabed, "DragCloseToSeabed"},
    {otDragAmplificationFactor, "DragAmplificationFactor"},
    {otLineTypeDiameter, "LineTypeDiameter"},
    {otStressStrainRelationship, "StressStrainRelationship"},
    {otCoatingOrLining, "CoatingOrLining"},
    {otContentsFlowVelocity, "ContentsFlowVelocity"},
    {otAddedMassRateOfChangeCloseToSurface, "AddedMassRateOfChangeCloseToSurface"},
    {otAddedMassCloseToSurface, "AddedMassCloseToSurface"},
    {otContactStiffness, "ContactStiffness"},
    {otSupportsStiffness, "SupportsStiffness"},
    {otConstraintTranslationalStiffness, "ConstraintTranslationalStiffness"},
    {otConstraintRotationalStiffness, "ConstraintRotationalStiffness"},
    {otConstraintTranslationalDamping, "ConstraintTranslationalDamping"},
    {otConstraintRotationalDamping, "ConstraintRotationalDamping"},
    {otAddedMassCloseToSeabed, "AddedMassCloseToSeabed"},
    {otSeabedTangentialResistance, "SeabedTangentialResistance"}
};

Orca::~Orca() {
	if (dll.GetHandle() != 0) {
		int status;
		
		if (wave) {
			DestroyDiffraction(wave, &status);
			if (status != 0)
				throwError("DestroyDiffraction");
		}
		
		if (flex) {
			DestroyModel(flex, &status);
			if (status != 0)
				throwError("DestroyModel");
		}
		FinaliseLibrary(&status);
		if (status != 0)
			throwError("FinaliseLibrary");
	}
}
	
bool Orca::InitDll(String _dllFile) {
	dllFile = _dllFile;
	if (!dll.Load(dllFile)) {
		BEM::PrintWarning(F(t_("OrcaFlex DLL is not found in '%s'"), dllFile));
		return false;
	}

	CreateModel  = DLLGetFunction(dll, void, C_CreateModel, (THHANDLE *handle, HWND hCaller, int *status));
	DestroyModel = DLLGetFunction(dll, void, C_DestroyModel,(THHANDLE handle, int *status));
	LoadData     = DLLGetFunction(dll, void, C_LoadDataW,   (THHANDLE handle, LPCWSTR wcs, int *status));
	SaveData     = DLLGetFunction(dll, void, C_SaveDataW,   (THHANDLE handle, LPCWSTR wcs, int *status));
	
	CreateDiffraction      = DLLGetFunction(dll, void, C_CreateDiffraction, 	  (THHANDLE *handle, int *status));
	DestroyDiffraction     = DLLGetFunction(dll, void, C_DestroyDiffraction,	  (THHANDLE handle, int *status));
	LoadDiffractionData    = DLLGetFunction(dll, void, C_LoadDiffractionDataW,    (THHANDLE handle, LPCWSTR wcs, int *status));
	SaveDiffractionData    = DLLGetFunction(dll, void, C_SaveDiffractionDataW,    (THHANDLE handle, LPCWSTR wcs, int *status));
	CalculateDiffraction   = DLLGetFunction(dll, void, C_CalculateDiffractionW,	  (THHANDLE handle, TProgressHandlerProc proc, int *status));
	LoadDiffractionResults = DLLGetFunction(dll, void, C_LoadDiffractionResultsW, (THHANDLE handle, LPCWSTR wcs, int *status));
	SaveDiffractionResults = DLLGetFunction(dll, void, C_SaveDiffractionResultsW, (THHANDLE handle, LPCWSTR wcs, int *status));
	TranslateDiffractionOutput = DLLGetFunction(dll, void, C_TranslateDiffractionOutput, (THHANDLE handle, int OutputType, int OutputSize, void *lpOutput, const TVector *lpReportingOrigins, int *status));	
	CalculateStatics	   = DLLGetFunction(dll, void, C_CalculateStaticsW, 	  (THHANDLE handle, TProgressHandlerProc proc, int *status));
	RunSimulation		   = DLLGetFunction(dll, void, C_RunSimulation2W, 		  (THHANDLE handle, TSimulationHandlerProc proc, const TRunSimulationParameters *lpRunSimulationParameters, int *status));
	LoadSimulation		   = DLLGetFunction(dll, void, C_LoadSimulationW,		  (THHANDLE handle, LPCWSTR wcs, int *status));
	SaveSimulation		   = DLLGetFunction(dll, void, C_SaveSimulationW,		  (THHANDLE handle, LPCWSTR wcs, int *status));
	GetTimeHistory2		   = DLLGetFunction(dll, void, C_GetTimeHistory2W,		  (THHANDLE handle, void *nil, const TPeriod *period, int varID, double *lpValues, int *status));
	GetVarID			   = DLLGetFunction(dll, void, C_GetVarIDW,				  (THHANDLE handle, LPCWSTR wcs, int *lpVarID, int *status));
	GetNumOfSamples		   = DLLGetFunction(dll, int,  C_GetNumOfSamples, 		  (THHANDLE handle, const TPeriod *period, int *status));
	EnumerateObjects	   = DLLGetFunction(dll, void, C_EnumerateObjectsW, 	  (THHANDLE handle, TEnumerateObjectsProc proc, int *lpNumOfObjects, int *status));
	EnumerateVars2		   = DLLGetFunction(dll, void, C_EnumerateVars2W, 		  (THHANDLE handle, const TObjectExtra2 *objectextra, int ResultType, 
																						TEnumerateVarsProc EnumerateVarsProc, int *lpNumberOfVars, int *status));
	ObjectCalled		   = DLLGetFunction(dll, void, C_ObjectCalledW,			  (THHANDLE handle, LPCWSTR lpObjectName, TObjectInfo *lpObjectInfo, int *status));
	CGetModelState		   = DLLGetFunction(dll, void, C_GetModelState,		  	  (THHANDLE handle, int *lpModelState, int *status));

	GetDataType_	   	   = DLLGetFunction(dll, void, C_GetDataTypeW,		  	  (THHANDLE handle, LPCWSTR name, int *lpType, int *status));
	GetDataRowCount_	   = DLLGetFunction(dll, void, C_GetDataRowCountW,		  (THHANDLE handle, LPCWSTR name, int *lpCount, int *status));
	GetDataInteger		   = DLLGetFunction(dll, void, C_GetDataIntegerW,		  (THHANDLE handle, LPCWSTR name, int index, int *lpData, int *status));
	GetDataDouble		   = DLLGetFunction(dll, void, C_GetDataDoubleW,		  (THHANDLE handle, LPCWSTR name, int index, double *lpData, int *status));
	GetDataString		   = DLLGetFunction(dll, int,  C_GetDataStringW,		  (THHANDLE handle, LPCWSTR name, int index, LPCWSTR lpData, int *status));

	SetDataInteger		   = DLLGetFunction(dll, void, C_SetDataIntegerW,		  (THHANDLE handle, LPCWSTR name, int index, int data, int *status));
	SetDataDouble		   = DLLGetFunction(dll, void, C_SetDataDoubleW,		  (THHANDLE handle, LPCWSTR name, int index, double data, int *status));
	SetDataString		   = DLLGetFunction(dll, int,  C_SetDataStringW,		  (THHANDLE handle, LPCWSTR name, int index, LPCWSTR lpData, int *status));
	
	SetModelThreadCount    = DLLGetFunction(dll, void, C_SetModelThreadCount, 	  (THHANDLE handle, int threadCount, int *status));
	GetModelThreadCount    = DLLGetFunction(dll, int,  C_GetModelThreadCount,     (THHANDLE handle, int *status));
	
	GetDiffractionOutput0  = DLLGetFunction(dll, void, C_GetDiffractionOutput,	  (THHANDLE handle, int OutputType, int *lpOutputSize, void *lpOutput, int *lpStatus));
	GetDiffractionState	   = DLLGetFunction(dll, void, C_GetDiffractionState,	  (THHANDLE handle, int *state, int *lpStatus));

	RegisterLicenceNotFoundHandler = DLLGetFunction(dll, void, C_RegisterLicenceNotFoundHandler, 	  (TLicenceNotFoundHandlerProc Handler, int *lpStatus));
	
	//GetDLLVersion		   = DLLGetFunction(dll, void, C_GetDLLVersionW,		  (TDLLVersionW *lpRequiredDLLVersion, TDLLVersionW *lpDLLVersion, int *lpOK, int *status));
	//GetFileCreatorVersion  = DLLGetFunction(dll, int,  C_GetFileCreatorVersionW,  (LPCWSTR lpFileName, LPWSTR lpVersion, int *status));
	
	GetLastErrorString = DLLGetFunction(dll, int,  C_GetLastErrorStringW, (LPCWSTR wcs));
	FinaliseLibrary    = DLLGetFunction(dll, void, C_FinaliseLibrary,     (int *status));
	
	return true;
}

int Orca::GetDiffractionOutput(THHANDLE handle, int OutputType, int *lpOutputSize, void *lpOutput) {
	int lpStatus;
	int state;
	GetDiffractionState(handle, &state, &lpStatus);
	if (lpStatus)
		throwError("Load GetDiffractionState");
	if (state != dsCalculationComplete) {
		*lpOutputSize = 0;
		return lpStatus;
	}
	GetDiffractionOutput0(handle, OutputType, lpOutputSize, lpOutput, &lpStatus);
	return lpStatus;
}

static String StringDuration(int64 duration) {
    if (duration < 60)
        return F("%d s", int(duration));
	else if (duration < 3600) {
        int minutes = int(duration/60);
        int seconds = duration%60;
        return F("%d:%02d m", minutes, seconds);
    } else if (duration < 86400) {
        int hours = int(duration/3600);
        int minutes = (duration%3600)/60;
        return F("%d:%02d h", hours, minutes);
    } else {
	    int days = int(duration/86400);
	    int hours = (duration%86400)/3600;
	    int minutes = (duration%3600)/60;
	
	    if (hours == 0 && minutes == 0)
	        return F("%d d", days);
	    else
	        return F("%d d %d:%02d h", days, hours, minutes);
    }
}

void __stdcall Orca::DiffractionHandlerProc(THHANDLE /*handle*/, LPCWSTR lpProgress, BOOL *lpCancel) {
	Time tm = GetSysTime();
	static int lastPerc = -1;
	String msg = WideToString(lpProgress);
	int perc = -1;
	int idp = msg.Find("%");
	if (idp >= 0) {
		int idbp = msg.ReverseFind(" ", idp);
		if (idbp >= 0) 
			perc = ScanInt(msg.Mid(idbp+1, idp-idbp));
	}
	if (lastPerc == perc) 
		return;
	
	lastPerc = perc;
	
	Time et;
	int64 duration;
	if (perc == 0) {
		*lpCancel = WhenPrint("Completed  0%");
		return;
	} else {
		int64 sec = tm - startCalc - noLicenseTime;
		duration = int64(100*sec/double(perc));
		et = startCalc + duration;
	}
	String send;
	if (Date(et) == Date(tm))
		send = F("%2d:%02d:%02d", et.hour, et.minute, et.second);
	else
		send = F("%", et);	
	
	*lpCancel = WhenPrint(F("Completed %2d%%. Estim. End: %s", perc, send) + F(". Estim. Duration: %s", StringDuration(duration))); 
}

void __stdcall Orca::StaticsHandlerProc(THHANDLE /*handle*/, LPCWSTR lpProgress, BOOL *lpCancel) {
	String msg = WideToString(lpProgress);
	*lpCancel = WhenPrint(msg);
}

void __stdcall Orca::LicenceNotFoundHandler(int action, BOOL *lpAttemptReconnection, INT_PTR *lpData) {
	switch (action) {
	case lrBegin:
		beginNoLicense = GetSysTime();
		Sleep(60*1000); 
		*lpAttemptReconnection = TRUE;
		WhenPrint("License lost. Attemping reconnection in a minute");
		*lpData = 1;
		return;
	case lrContinue:
		*lpAttemptReconnection = TRUE;
		Sleep(60*1000);
		WhenPrint(F("License lost for %d min. Attemping reconnection in a minute", *lpData));
		(*lpData)++; 
		return;
	case lrEnd:
		WhenPrint("License definitively lost");
		noLicenseTime += (GetSysTime() - beginNoLicense);
	}
}

void __stdcall Orca::SimulationHandlerProc(THHANDLE /*handle*/, double simulationTime, double simulationStart, double simulationStop, BOOL *lpCancel) {
	Time tm = GetSysTime();
	if (IsNull(startCalc)) {		// Time starts here. Statics calculation delay is discarded
		startCalc = tm;
		return;
	} else if (tm - lastLog < deltaLogSimulation)
		return;
	
	lastLog = tm;
	
	double elapsed  = simulationTime - simulationStart,
		   total    = simulationStop - simulationStart;

	int64  sec = tm - startCalc - noLicenseTime,
		   duration  = int64(sec*(total/elapsed));		// sec*total/elapsed - sec

	Time et = startCalc + duration;		
	String send;
	if (Date(et) == Date(tm))
		send = F("%2d:%02d:%02d", et.hour, et.minute, et.second);
	else
		send = F("%", et);					   					  	

	*lpCancel = WhenPrint(F("Completed %2d%%. Estim. End: %s", 100.*elapsed/total, send) + F(". Estim. Duration: %s. Clk/Sim: %.1f", StringDuration(duration), sec/elapsed)); 
}

void __stdcall Orca::EnumerateObjectsProc(THHANDLE /*handle*/, const TObjectInfo *info) {
	objTypes << info->ObjectType;
	WString str(info->ObjectName);
	objNames << str.ToString();
	objHandles << info->ObjectHandle;
}

void __stdcall Orca::EnumerateVarsProc(const TVarInfo *lpVarInfo) {
	int id = Find(varIDs, lpVarInfo->VarID);
	if (id < 0 || (actualBlade > 0 && varBlades[id] != actualBlade)) {
		varIDs << lpVarInfo->VarID;
		varBlades << actualBlade;
		varNames << WideToString(lpVarInfo->lpVarName);
		varFullNames << WideToString(lpVarInfo->lpFullName);
		varUnits << WideToString(lpVarInfo->lpVarUnits);
	}
}

String Orca::FileVersionBin(String filename) {
	FileInBinary file(filename);
	if (!file)
		throw Exc(F(t_("FileVersionBin '%s' does not found"), filename));
	
	file.Read<char>();
	
	StringBuffer nstr(8);
	for (int i = 0; i < 8; ++i)
		nstr[i] = file.Read<char>();
	String str = ToUpper(String(nstr));
	
	if (ToUpper("OrcaWave") != str && ToUpper("OrcaFlex") != str)
		return String();
	
	file.Read<char>();
	
	int ver = file.Read<char>();
	
	String ret = FormatInt(ver) + ".";
	
	file.Read<char>();
	file.Read<char>();
	
	ret << file.Read<char>();
	ret << file.Read<char>();
		
	return ret;
}

String Orca::FileVersionYml(String filename) {
	FileIn file(filename);
	if (!file)
		throwError("FileVersionYml");
	
	Utf8BOM(file);
	
	String str = Trim(file.GetLine());
	
	if (!str.StartsWith("%YAML"))
		return String();
	
	for (int i = 0; i < 10; ++i) {
		str = Trim(file.GetLine());
		str.Replace(" ", "");
		if (str.StartsWith("#Program:")) {
			int pos = str.FindAfter("OrcaWave");
			if (pos > 0) 
				return str.Mid(pos);
		}
	}
	return String();
}

String Orca::FileVersion(String filename) {
	String ret = FileVersionBin(filename);
	if (ret.IsEmpty())
		ret = FileVersionYml(filename);
	if (ret.IsEmpty()) 	
		return "unknown";
	else
		return ret;
}

bool Orca::InitNewest() {
	return InitVersion("");
}

bool Orca::InitFile(String filename) {
	return InitVersion(fileVersion = FileVersion(filename));
}

String Orca::GetVersionString(String version) {
	UVector<String> ver = Split(version, '.');
	String ret;
	ret << ver[0] << "." << ver[1] << String(char(ScanInt(ver[2])) + 'a', 1);
	return ret;
}

double Orca::GetVersionNumber(String version) {
	UVector<String> ver = Split(version, '.');
	String ret;
	ret << ver[0] << "." << ver[1];
	return ScanDouble(ret);
}
	
bool Orca::InitVersion(String version) {
	UArray<SoftwareDetails> orcadata = GetSoftwareDetails("*OrcaFlex*");	// Get installed versions
	
	for (int i = orcadata.size()-1; i >= 0; --i) {		
		if (orcadata[i].version.IsEmpty())		// Lack of data
			orcadata.Remove(i);
		if (orcadata[i].path.IsEmpty()) {		// Path reconstructed
			String pth = orcadata[i].name;
			pth.Replace("OrcaFlex", "");
			pth = GetProgramsFolderX86() / "Orcina" / "OrcaFlex" / Trim(pth);
			if (!DirectoryExists(pth))
				orcadata.Remove(i);
			orcadata[i].path = pth;
		}
	}

	if (orcadata.IsEmpty()) {
		BEM::PrintWarning(F("\n") + t_("OrcaFlex is not installed"));
		return false;
	}
		
	int iversion = -1;
	
	if (version.IsEmpty() || version == "unknown") {												// Get the newest version from the installed
		iversion = 0;
		UVector<int> version0 = orcadata[0].GetVersion();
		for (int i = 1; i < orcadata.size(); ++i) {
			UVector<int> versionn = orcadata[i].GetVersion();
			if (SoftwareDetails::IsHigherVersion(versionn, version0) > 0)	// Version are numbers separated by .
				iversion = i;
		}
	} else {
		double lowest = 1000, highest = 0;
		int ilowest, ihighest;
		for (int i = 0; i < orcadata.size(); ++i) {
			double number = GetVersionNumber(orcadata[i].version);
			if (number < lowest) {
				lowest = number;
				ilowest = i;
			}
			if (number > highest) {
				highest = number;
				ihighest = i;
			}
			if (GetVersionString(orcadata[i].version).StartsWith(version)) {		// 11.6 with 11.6b matches
				iversion = i;
				break;
			}
		}
		if (iversion < 0) {		// Trying to use the most compatible version available
			double number = ScanDouble(version);
			if (number <= lowest) {
				iversion = ilowest;
				BEM::PrintWarning("\n" + F(t_("Version %s is not installed. Version %.1f will be used instead"), version, lowest));
			} else if (number >= highest) {
			 	iversion = ihighest;
			 	BEM::PrintWarning("\n" + F(t_("Version %s is not installed. Version %.1f will be used instead"), version, highest));
			} else {
				iversion = ihighest;		
				BEM::PrintWarning("\n" + F(t_("Version %s is not installed. Version %.1f will be used instead"), version, highest));
			}
		}			
	}
	
	BEM::Print("\nAvailable OrcaFlex versions:");
	for (int i = 0; i < orcadata.size(); ++i) {
		String str = "\n";
		if (i == iversion)
			str << "Used-";
		else
			str << "    -";
		str << F("%s. Version: %s. Path: '%s'", orcadata[i].name, orcadata[i].version, orcadata[i].path);
		BEM::Print(str);
	}
	dllVersion = GetVersionString(orcadata[iversion].version);
	BEM::Print(F("\nBEMRosetta OrcaFlex version: %s", BEMRVersion()));
	
	String arch;
#ifdef CPU_64
	arch = "Win64";
#else
	arch = "Win32";
#endif
	String path = orcadata[iversion].path / "OrcFxAPI" / arch / "OrcFxAPI.dll";	// Assembles the path
	
	return InitDll(path);
}
		
int Orca::GetDataType(THHANDLE handle, const wchar_t *name) {
	int status;
	int ret;
	
	GetDataType_(handle, name, &ret, &status);
	if (status != 0)
		throwError(F("Load GetDataType %s", WString(name).ToString()));	
	return ret;
}

int Orca::GetDataRowCount(THHANDLE handle, const wchar_t *name) {
	int status;
	int ret;
	
	GetDataRowCount_(handle, name, &ret, &status);
	if (status != 0)
		throwError(F("Load GetDataRowCount %s", WString(name).ToString()));	
	return ret;
}

int Orca::GetInt(THHANDLE handle, const wchar_t *name, int id) {
	int status;
	int ret;
	
	GetDataInteger(handle, name, id, &ret, &status);
	if (status != 0)
		throwError(F("Load GetDataInteger %s", name));	
	return ret;
}

double Orca::GetDouble(THHANDLE handle, const wchar_t *name, int id) {
	int status;
	double ret;
	
	GetDataDouble(handle, name, id, &ret, &status);
	if (status != 0)
		throwError(F("Load GetDataDouble %s", WString(name).ToString()));	
	return ret;
}
	
String Orca::GetString(THHANDLE /*handle*/, const wchar_t *name, int id) {
	int status;
		
	int len = GetDataString(wave, name, id, NULL, &status);
	if (status != 0)
		throwError(F("Load GetDataString %s", WString(name).ToString()));	
	Buffer<wchar_t> rw((size_t)len);
	LPWSTR wcs = (LPWSTR)rw.begin();
	GetDataString(wave, name, id, wcs, &status);
	if (status != 0)
		throwError(F("Load GetDataString 2 %s", WString(name).ToString()));	
	return WideToString(wcs, len);
}

void Orca::SetInt(THHANDLE handle, const wchar_t *name, int val, int id) {
	int status;
	
	SetDataInteger(handle, name, id, val, &status);
	if (status != 0)
		throwError(F("Load SetDataInteger %s", WString(name).ToString()));	
}

void Orca::SetDouble(THHANDLE handle, const wchar_t *name, double val, int id) {
	int status;
	
	SetDataDouble(handle, name, id, val, &status);
	if (status != 0)
		throwError(F("Load SetDataDouble %s", WString(name).ToString()));	
}
	
void Orca::SetString(THHANDLE /*handle*/, const wchar_t *name, const String &val, int id) {
	int status;
	
	LPCWSTR wcs;
	StringToWide(val, wcs); 
	
	SetDataString(wave, name, -1, wcs, &status);
	if (status != 0)
		throwError(F("Load SetDataString %s", WString(name).ToString()));	
}

void Orca::LoadParameters(Hydro &hy, const Value3D &c0) {
	int sz, wrongsz;
	
	OrcaFactors factor;	
	
	factor.len = FactorLen(GetString(wave, L"LengthUnits"));
	factor.mass = FactorMass(GetString(wave, L"MassUnits"));
	factor.force = FactorForce(GetString(wave, L"ForceUnits"));

	factor.Update();

	hy.dt.symX = hy.dt.symY = false;
	hy.dt.len = 1;
	
	hy.dt.g = GetDouble(wave, L"g")*factor.len;

	hy.dt.h = GetDouble(wave, L"WaterDepth");
	if (hy.dt.h == 1e307)
		hy.dt.h = -1;
	else
		hy.dt.h *= factor.len;
	
	hy.dt.rho = GetDouble(wave, L"WaterDensity")*factor.mass/factor.len/factor.len/factor.len;
			
	if (GetDiffractionOutput(wave, dotAngularFrequencies, &sz, NULL))
		throwError("Load dotAngularFrequencies");	
	
	hy.dt.Nf = sz/(int)sizeof(double);
	hy.dt.w.SetCount(hy.dt.Nf);
	if (GetDiffractionOutput(wave, dotAngularFrequencies, &sz, hy.dt.w.begin()))
		throwError("Load dotAngularFrequencies 2");	
		
	if (GetDiffractionOutput(wave, dotHeadings, &sz, NULL))
		throwError("Load dotHeadings");	
	
	hy.dt.Nh = sz/(int)sizeof(double);
	hy.dt.head.SetCount(hy.dt.Nh);
	if (GetDiffractionOutput(wave, dotHeadings, &sz, hy.dt.head.begin()))
		throwError("Load dotHeadings 2");				
	
	hy.dt.Nb = GetInt(wave, L"NumberOfIncludedBodies");
	
	Buffer<TVector> origins((size_t)hy.dt.Nb);
	if (!IsNull(c0)) {
		for (int ib = 0; ib < hy.dt.Nb; ++ib) {
			origins[ib][0] = c0.x;
			origins[ib][1] = c0.y;
			origins[ib][2] = c0.z;
		}	
	}
	
	if (GetDiffractionOutput(wave, dotHydrostaticResults, &sz, NULL))
		throwError("Load dotHydrostaticResults");
	
	if (dllVersion.StartsWith("11.5")) {
		if (sz/hy.dt.Nb != sizeof(TDiffractionBodyHydrostaticInfo_1_5))
			throwError(F("Incompatible OrcaFlex version. TDiffractionBodyHydrostaticInfo size does not match (%d != %d)", 
								sz/hy.dt.Nb, (int)sizeof(TDiffractionBodyHydrostaticInfo_1_5)));			
		LoadDiffractionBodyHydrostatic<TDiffractionBodyHydrostaticInfo_1_5>(hy, sz, factor, c0);
	} else {
		if (sz/hy.dt.Nb != sizeof(TDiffractionBodyHydrostaticInfo_1_6))
			throwError(F("Incompatible OrcaFlex version. TDiffractionBodyHydrostaticInfo size does not match (%d != %d)", 
								sz/hy.dt.Nb, (int)sizeof(TDiffractionBodyHydrostaticInfo_1_6)));			
		LoadDiffractionBodyHydrostatic<TDiffractionBodyHydrostaticInfo_1_6>(hy, sz, factor, c0);
	} 
	
	auto LoadAB = [&](UArray<UArray<VectorXd>> &ab, int type, const char *stype, const Matrix<double, 6, 6> &factor) {
		hy.Initialize_AB(ab);
	
		if (GetDiffractionOutput(wave, type, &sz, NULL))
			throwError("Load dotAddedMass_Radiation");	
		
		if (sz/(int)sizeof(double) != (wrongsz = 6*hy.dt.Nb*6*hy.dt.Nb*hy.dt.Nf))		
			throw Exc(F("Wrong %s size (%d <> %d)", stype, int(sz/(int)sizeof(double)), wrongsz));
		
		MultiDimMatrixRowMajor<double> a(hy.dt.Nf, 6*hy.dt.Nb, 6*hy.dt.Nb);
		if (GetDiffractionOutput(wave, type, &sz, a.begin()))
			throwError("Load dotAddedMass_Radiation 2");		
		
		if (!IsNull(c0)) {
			int status;
			TranslateDiffractionOutput(wave, type, sz, a.begin(), origins.begin(), &status);
			if (status != 0)
				throwError("Load dotAddedMass_Radiation 3");
		}
		
		for (int r = 0; r < 6*hy.dt.Nb; ++r)
			for (int c = 0; c < 6*hy.dt.Nb; ++c)
				for (int ifr = 0; ifr < hy.dt.Nf; ++ifr)
		 			ab[r][c][ifr] = a(ifr, r, c)*factor(r%6, c%6);
	};
	
	LoadAB(hy.dt.A, dotAddedMass, "added mass", factor.A);
	LoadAB(hy.dt.B, dotDamping, "radiation damping", factor.B);
	
	if (GetDiffractionOutput(wave, dotInfiniteFrequencyAddedMass, &sz, NULL))
		throwError("Load dotInfiniteFrequencyAddedMass");	
	
	if (sz/(int)sizeof(double) != (wrongsz = 6*hy.dt.Nb*6*hy.dt.Nb))
		throw Exc(F("Wrong %s size (%d <> %d)", "infinite frequency added mass", int(sz/(int)sizeof(double)), wrongsz));
	
	MultiDimMatrixRowMajor<double> a(6*hy.dt.Nb, 6*hy.dt.Nb);
	if (GetDiffractionOutput(wave, dotInfiniteFrequencyAddedMass, &sz, a.begin()))
		throwError("Load dotInfiniteFrequencyAddedMass 2");		
	
	if (!IsNull(c0)) {
		int status;
		TranslateDiffractionOutput(wave, dotInfiniteFrequencyAddedMass, sz, a.begin(), origins.begin(), &status);
		if (status != 0)
			throwError("Load dotInfiniteFrequencyAddedMass 3");
	}
		
	hy.dt.Ainf.resize(6*hy.dt.Nb, 6*hy.dt.Nb);
	for (int r = 0; r < 6*hy.dt.Nb; ++r)
		for (int c = 0; c < 6*hy.dt.Nb; ++c)
	 		hy.dt.Ainf(r, c) = a(r, c)*factor.A(r%6, c%6);	
	
	
	auto LoadF = [&](Hydro::Forces &f, int type, const char *stype, const Eigen::Vector<double, 6> &factor)->bool {
		if (GetDiffractionOutput(wave, type, &sz, NULL))
			throwError("Load dotLoadRAOs");	
		
		if (sz == 0)
			return false;
		
		if (sz/(int)sizeof(TComplex) != (wrongsz = 6*hy.dt.Nb*hy.dt.Nf*hy.dt.Nh))
			throw Exc(F("Wrong %s size (%d <> %d)", stype, int(sz/(int)sizeof(TComplex)), wrongsz));
		
		hy.Initialize_Forces(f);
		
		MultiDimMatrixRowMajor<TComplex> a(hy.dt.Nh, hy.dt.Nf, 6*hy.dt.Nb);
		if (GetDiffractionOutput(wave, type, &sz, a.begin()))
			throwError("Load dotLoadRAOs 2");		
		
		if (!IsNull(c0)) {
			int status;
			TranslateDiffractionOutput(wave, type, sz, a.begin(), origins.begin(), &status);
			if (status != 0)
				throwError("Load dotLoadRAOs 3");
		}		
		
		for (int ib = 0; ib < hy.dt.Nb; ++ib) 
			for (int idf = 0; idf < 6; ++idf) 
				for (int ih = 0; ih < hy.dt.Nh; ++ih) 
					for (int ifr = 0; ifr < hy.dt.Nf; ++ifr) {
						f[ib][ih](ifr, idf).real(a(ih, ifr, idf + 6*ib).Re*factor(idf));
						f[ib][ih](ifr, idf).imag(a(ih, ifr, idf + 6*ib).Im*factor(idf));
					}
		return true;
	};
	
	if (!LoadF(hy.dt.ex, dotLoadRAOsDiffraction, "excitation force diffraction", factor.F))
		LoadF(hy.dt.ex, dotLoadRAOsHaskind, "excitation force Haskind", factor.F);
			
	LoadF(hy.dt.rao, dotDisplacementRAOs, "RAO", factor.RAO);
	
	if (GetDiffractionOutput(wave, dotQTFAngularFrequencies, &sz, NULL))
		throwError("Load dotAngularFrequencies");	

	Buffer<double> qfreq(sz/(int)sizeof(double));
	if (GetDiffractionOutput(wave, dotQTFAngularFrequencies, &sz, qfreq))
		throwError("Load dotQTFAngularFrequencies 2");	
	
	sz /= sizeof(double);
	int Nqw = sz/3;
	UVector<double> qw;
	for (int i = 0; i < sz; i += 3) 
		FindAdd(qw, qfreq[i]);
	Sort(qw);
	Copy(qw, hy.dt.qw);
	
	if (GetDiffractionOutput(wave, dotMeanDriftHeadingPairs, &sz, NULL))
		throwError("Load dotMeanDriftHeadingPairs");	
	
	Buffer<double> qmh(sz/(int)sizeof(double));
	if (GetDiffractionOutput(wave, dotMeanDriftHeadingPairs, &sz, qmh.begin()))
		throwError("Load dotMeanDriftHeadingPairs 2");	

	sz /= (2*sizeof(double));
	hy.dt.mdhead.resize(sz);
	for (int i = 0; i < sz; i++) 
		hy.dt.mdhead[i] = std::complex<double>(qmh[2*i], qmh[2*i+1]);
	
	auto LoadMD = [&](int type, const char *stype)->bool {
		if (GetDiffractionOutput(wave, type, &sz, NULL))
			throwError(F("Load %s", stype));	
	
		if (sz == 0)
			return false;
		
		if (sz/(int)sizeof(TComplex) != (wrongsz = 6*hy.dt.Nb*hy.dt.Nf*int(hy.dt.mdhead.size())))
			throwError(F("Wrong %s size (%d <> %d)", stype, int(sz/(int)sizeof(TComplex)), wrongsz));
		
		MultiDimMatrixRowMajor<TComplex> md((int)hy.dt.mdhead.size(), hy.dt.Nf, 6*hy.dt.Nb);
		if (GetDiffractionOutput(wave, type, &sz, md.begin()))
			throwError(F("Load %s 2", stype));		
		
		Hydro::Initialize_MD(hy.dt.md, hy.dt.Nb, int(hy.dt.mdhead.size()), hy.dt.Nf);
		
		int Nb = hy.dt.Nb;
		if (type == dotMeanDriftLoadControlSurface)
			hy.dt.mdtype = 7;
		else if (type == dotMeanDriftLoadPressureIntegration)
			hy.dt.mdtype = 9;
		else {
			hy.dt.mdtype = 8;
			Nb = 1;			// Momentum Conservation handles only 1 body
		}
		
		for (int ib = 0; ib < Nb; ++ib) 
			for (int ih = 0; ih < hy.dt.mdhead.size(); ++ih) 
				for (int idf = 0; idf < 6; ++idf) 
					for (int ifr = 0; ifr < hy.dt.Nf; ++ifr) {
						double re = md(ih, ifr, 6*ib+idf).Re;
						double im = md(ih, ifr, 6*ib+idf).Im;
						hy.dt.md[ib][ih][idf](ifr) = Sign(re)*sqrt(sqr(re) + sqr(im))*factor.MD(idf);
					}
					
		return true;
	};
	
	if (!LoadMD(dotMeanDriftLoadControlSurface, "Mean Drift Control Surface"))
		if (!LoadMD(dotMeanDriftLoadPressureIntegration, "Mean Drift Pressure Integration"))
			LoadMD(dotMeanDriftLoadMomentumConservation, "Mean Drift Momentum Conservation");

	if (GetDiffractionOutput(wave, dotQTFHeadingPairs, &sz, NULL))
		throwError("Load dotQTFHeadingPairs");	
				
	Buffer<double> qh((size_t)sz/sizeof(double));
	if (GetDiffractionOutput(wave, dotQTFHeadingPairs, &sz, qh.begin()))
		throwError("Load dotQTFHeadingPairs 2");	
	
	sz /= (2*sizeof(double));
	hy.dt.qhead.resize(sz);
	for (int i = 0; i < sz; i++) {
		hy.dt.qhead[i].real(qh[2*i]);
		hy.dt.qhead[i].imag(qh[2*i+1]);
	}
	
	auto LoadQTF = [&](int type, const char *stype)->bool {
		MultiDimMatrixRowMajor<TComplex> qtf, qtfDirect;
		{
			if (GetDiffractionOutput(wave, type, &sz, NULL))
				throwError(F("Load %s", stype));	
		
			if (sz == 0)
				return false;
			
			if (sz/(int)sizeof(TComplex) != (wrongsz = 6*hy.dt.Nb*Nqw*int(hy.dt.qhead.size())))
				throw Exc(F("Wrong %s size (%d <> %d)", stype, int(sz/(int)sizeof(TComplex)), wrongsz));
			
			qtf.Resize((int)hy.dt.qhead.size(), Nqw, 6*hy.dt.Nb);
			if (GetDiffractionOutput(wave, type, &sz, qtf.begin()))
				throwError(F("Load %s 2", stype));		
		}
		{
			if (GetDiffractionOutput(wave, dotDirectPotentialLoad, &sz, NULL))
				throwError(F("Load %s", stype));	
		
			if (sz == 0)
				return false;
			
			if (sz/(int)sizeof(TComplex) != (wrongsz = 6*hy.dt.Nb*Nqw*int(hy.dt.qhead.size())))
				throw Exc(F("Wrong %s size (%d <> %d)", stype, int(sz/(int)sizeof(TComplex)), wrongsz));
			
			qtfDirect.Resize((int)hy.dt.qhead.size(), Nqw, 6*hy.dt.Nb);
			if (GetDiffractionOutput(wave, dotDirectPotentialLoad, &sz, qtfDirect.begin()))
				throwError(F("Load %s 2", stype));		
		}
		int Nb = hy.dt.Nb;
		
		for (int ib = 0; ib < Nb; ++ib) 
			for (int ih = 0; ih < hy.dt.qhead.size(); ++ih) 
				for (int idf = 0; idf < 6; ++idf) 
					for (int ifr = 0, iNqw = 0; ifr < 3*Nqw; ifr += 3, iNqw++) {
						qtf(ih, iNqw, 6*ib + idf).Re += qtfDirect(ih, iNqw, 6*ib + idf).Re;
						qtf(ih, iNqw, 6*ib + idf).Im += qtfDirect(ih, iNqw, 6*ib + idf).Im;
					}
					
		Hydro::Initialize_QTF(hy.dt.qtfsum, hy.dt.Nb, int(hy.dt.qhead.size()), int(hy.dt.qw.size()));
		Hydro::Initialize_QTF(hy.dt.qtfdif, hy.dt.Nb, int(hy.dt.qhead.size()), int(hy.dt.qw.size()));
		
		if (type == dotQuadraticLoadFromControlSurface)
			hy.dt.qtftype = 7;
		else if (type == dotQuadraticLoadFromPressureIntegration)
			hy.dt.qtftype = 9;
	
		for (int ib = 0; ib < Nb; ++ib) 
			for (int ih = 0; ih < hy.dt.qhead.size(); ++ih) 
				for (int idf = 0; idf < 6; ++idf) 
					for (int ifr = 0, iNqw = 0; ifr < 3*Nqw; ifr += 3, iNqw++) {
						double freq1 = qfreq[ifr];
						double freq2 = qfreq[ifr+1];
						double freq12= qfreq[ifr+2];
						int ifr1 = Find(hy.dt.qw, freq1);
						int ifr2 = Find(hy.dt.qw, freq2);
						if (abs(freq1 + freq2 - freq12) < 0.001)
							hy.dt.qtfsum[ib][ih][idf](ifr1, ifr2) = std::complex<double>(qtf(ih, iNqw, 6*ib+idf).Re, 
																					  qtf(ih, iNqw, 6*ib+idf).Im)*factor.F(idf);
						else 
							hy.dt.qtfdif[ib][ih][idf](ifr1, ifr2) = std::complex<double>(qtf(ih, iNqw, 6*ib+idf).Re, 
																					  qtf(ih, iNqw, 6*ib+idf).Im)*factor.F(idf);
					}

			
		return true;
	};
		
	if (!LoadQTF(dotQuadraticLoadFromControlSurface, "QTF Control Surface"))
		LoadQTF(dotQuadraticLoadFromPressureIntegration, "QTF Pressure Integration");

	int Np;
	if (GetDiffractionOutput(wave, dotPanelCount, &sz, NULL))
		throwError("Load dotPanelCount");
	if (GetDiffractionOutput(wave, dotPanelCount, &sz, &Np))
		throwError("Load dotPanelCount 2");
	
	if (GetDiffractionOutput(wave, dotPanelGeometry, &sz, NULL))
		throwError("Load dotPanelGeometry");			
	
	UVector<int> panelId(Np), panelIb(Np);
	
	hy.dt.msh.SetCount(hy.dt.Nb);
	for (int ib = 0; ib < hy.dt.Nb; ++ib) {
		hy.dt.msh[ib].dt.SetCode(Body::ORCA_OWR);
		if (!dllVersion.StartsWith("11.5"))
			;
		else if (IsNull(c0))
			hy.dt.msh[ib].dt.c0 = Value3D(0, 0, 0);
		else {
			hy.dt.msh[ib].dt.c0 = c0;
			hy.GetC();
		}
		hy.dt.msh[ib].dt.name = GetString(wave, L"BodyName", ib+1);
	}
	
	if (dllVersion.StartsWith("11.5")) {
		if (sz/Np != sizeof(TDiffractionPanelGeometry_1_5))
			throwError(F("Incompatible OrcaFlex version. TDiffractionPanelGeometry size does not match (%d != %d)", 
									sz/Np, (int)sizeof(TDiffractionPanelGeometry_1_5)));	
		LoadDiffractionPanelGeometry<TDiffractionPanelGeometry_1_5>(hy, sz, factor, Np, panelId, panelIb);
	}
	else {
		if (sz/Np != sizeof(TDiffractionPanelGeometry_1_6))
			throwError(F("Incompatible OrcaFlex version. TDiffractionPanelGeometry size does not match (%d != %d)", 
									sz/Np, (int)sizeof(TDiffractionPanelGeometry_1_6)));	
		LoadDiffractionPanelGeometry<TDiffractionPanelGeometry_1_6>(hy, sz, factor, Np, panelId, panelIb);	
	}	

	for (int ib = 0; ib < hy.dt.Nb; ++ib) {
		SetInt(wave, L"SelectedBodyIndex", ib+1, 0);
		Value3D meshPosition;
		meshPosition.x = GetDouble(wave, L"BodyMeshPositionX", 1);
		meshPosition.y = GetDouble(wave, L"BodyMeshPositionY", 1);
		meshPosition.z = GetDouble(wave, L"BodyMeshPositionZ", 1);
		Value3D meshRotation;
		meshRotation.x = GetDouble(wave, L"BodyMeshHeel", 1);
		meshRotation.y = GetDouble(wave, L"BodyMeshTrim", 1);
		meshRotation.z = GetDouble(wave, L"BodyMeshHeading", 1);		
				
		hy.dt.msh[ib].dt.cg.x = GetDouble(wave, L"BodyCentreOfMassx");
		hy.dt.msh[ib].dt.cg.y = GetDouble(wave, L"BodyCentreOfMassy");
		hy.dt.msh[ib].dt.cg.z = GetDouble(wave, L"BodyCentreOfMassz");
		hy.dt.msh[ib].dt.cg.Rotate(meshRotation, meshPosition, RotationOrder::ZYX);
		hy.dt.msh[ib].dt.cg += meshPosition;

		String origin = GetString(wave, L"BodyOriginType");
		if (origin == "User specified") {	
			hy.dt.msh[ib].dt.c0.x = GetDouble(wave, L"BodyUserOriginx");
			hy.dt.msh[ib].dt.c0.y = GetDouble(wave, L"BodyUserOriginy");
			hy.dt.msh[ib].dt.c0.z = GetDouble(wave, L"BodyUserOriginz");
			hy.dt.msh[ib].dt.c0.Rotate(meshRotation, meshPosition, RotationOrder::ZYX);
			hy.dt.msh[ib].dt.c0 += meshPosition;
		} else if (origin == "Centre of mass")
			hy.dt.msh[ib].dt.c0 = clone(hy.dt.msh[ib].dt.cg);
		else if (origin == "Free surface") {
			hy.dt.msh[ib].dt.c0.x = meshPosition.x;
			hy.dt.msh[ib].dt.c0.y = meshPosition.y;
			hy.dt.msh[ib].dt.c0.z = 0;
		} else
			throwError(F("Unknown BodyOriginType '%s'", origin));
	}
	
	const wchar_t *sdof[] = {L"x", L"y", L"z", L"Rx", L"Ry", L"Rz"};
	wchar_t name[100];
	
	hy.dt.Cmoor.setZero(6*hy.dt.Nb, 6*hy.dt.Nb);
	hy.dt.Dlin.setZero(6*hy.dt.Nb, 6*hy.dt.Nb);
	
	if (ToLower(GetString(wave, L"EnableMultibodyConstraints", 0)) == "no") {
		for (int ib = 0; ib < hy.dt.Nb; ++ib) {
			SetInt(wave, L"SelectedBodyIndex", ib+1, 0);
			for (int col = 0; col < 6; ++col) {
				swprintf(name, 100, L"BodyExternalStiffnessMatrix%ls", sdof[col]);
			    for (int row = 0; row < 6; ++row)
			        hy.dt.Cmoor(row + 6*ib, col + 6*ib) = GetDouble(wave, name, row + 1)*factor.K(row, col);
			}
			for (int col = 0; col < 6; ++col) {
				swprintf(name, 100, L"BodyExternalDampingMatrix%ls", sdof[col]);
			    for (int row = 0; row < 6; ++row)
			        hy.dt.Dlin(row + 6*ib, col + 6*ib) = GetDouble(wave, name, row + 1)*factor.Dlin(row, col);
			}
		}
	} else {
		for (int ib1 = 0; ib1 < hy.dt.Nb; ++ib1) {
			SetString(wave, L"MultibodyConstraintsSelectedColumnBody", hy.dt.msh[ib1].dt.name, 0);
			for (int ib2 = 0; ib2 < hy.dt.Nb; ++ib2) {	
				SetString(wave, L"MultibodyConstraintsSelectedRowBody", hy.dt.msh[ib2].dt.name, 0);
				for (int col = 0; col < 6; ++col) {
					swprintf(name, 100, L"MultibodyExternalStiffnessMatrix%ls", sdof[col]);
				    for (int row = 0; row < 6; ++row)
				        hy.dt.Cmoor(row + 6*ib2, col + 6*ib1) += GetDouble(wave, name, row + 1)*factor.K(row, col);
				}
			}
		}
		for (int ib1 = 0; ib1 < hy.dt.Nb; ++ib1) {
			SetString(wave, L"MultibodyConstraintsSelectedColumnBody", hy.dt.msh[ib1].dt.name, 0);
			for (int ib2 = 0; ib2 < hy.dt.Nb; ++ib2) {	
				SetString(wave, L"MultibodyConstraintsSelectedRowBody", hy.dt.msh[ib2].dt.name, 0);
				for (int col = 0; col < 6; ++col) {
					swprintf(name, 100, L"MultibodyExternalDampingMatrix%ls", sdof[col]);
				    for (int row = 0; row < 6; ++row)
				        hy.dt.Dlin(row + 6*ib2, col + 6*ib1) += GetDouble(wave, name, row + 1)*factor.Dlin(row, col);
				}
			}
		}
	}
	
	if (hy.dt.Cmoor.maxCoeff() < EPS_LEN)
		hy.dt.Cmoor = Eigen::MatrixXd();
	if (hy.dt.Dlin.maxCoeff() < EPS_LEN)
		hy.dt.Dlin = Eigen::MatrixXd();
		
	for (int ib = 0; ib < hy.dt.Nb; ++ib) 
		hy.dt.msh[ib].AfterLoad(hy.dt.rho, hy.dt.g, false, true);
	
	if (GetDiffractionOutput(wave, dotPanelPressureRadiation, &sz, NULL))
		throwError("Load dotPanelPressureRadiation");			
	
	if (sz > 0) {
		if (sz/(int)sizeof(TComplex) != (wrongsz = 6*hy.dt.Nb*hy.dt.Nf*Np))
			throwError(F("Wrong %s size (%d <> %d)", "dotPanelPressureRadiation", int(sz/(int)sizeof(TComplex)), wrongsz));
					
		MultiDimMatrixRowMajor<TComplex> presRad(6*hy.dt.Nb, hy.dt.Nf, Np);
		if (GetDiffractionOutput(wave, dotPanelPressureRadiation, &sz, presRad.begin()))
			throwError("Load dotPanelPressureRadiation 2");
		
		hy.Initialize_PotsRad();
		for (int ifr = 0; ifr < hy.dt.Nf; ++ifr) {
			double rho_w = hy.dt.rho*hy.dt.w[ifr];
			for (int ip = 0; ip < Np; ++ip) {
				for (int ib = 0; ib < hy.dt.Nb; ++ib)
					for (int idf = 0; idf < 6; ++idf) {
						const TComplex &c = presRad(idf + 6*ib, ifr, ip);
						if (ib == panelIb[ip])
							hy.dt.pots_rad[panelIb[ip]][panelId[ip]][idf][ifr] += factor.force*std::complex<double>(c.Im, -c.Re)/rho_w; // p = -iρωΦ ; Φ = [Im(p) - iRe(p)]/ρω
					}
			}
		}
	}
	
	if (GetDiffractionOutput(wave, dotPanelPressureDiffraction, &sz, NULL))
		throwError("Load dotPanelPressureDiffraction");	
	
	if (sz > 0) {
		if (sz/(int)sizeof(TComplex) != (wrongsz = hy.dt.Nh*hy.dt.Nf*Np))
			throwError(F("Wrong %s size (%d <> %d)", "dotPanelPressureDiffraction", int(sz/(int)sizeof(TComplex)), wrongsz));
			
		MultiDimMatrixRowMajor<TComplex> pres(hy.dt.Nh, hy.dt.Nf, Np);
		if (GetDiffractionOutput(wave, dotPanelPressureDiffraction, &sz, pres.begin()))
			throwError("Load dotPanelPressureDiffraction 2");
		
		hy.Initialize_PotsIncDiff(hy.dt.pots_dif);
		for (int ifr = 0; ifr < hy.dt.Nf; ++ifr) {
			double rho_w = hy.dt.rho*hy.dt.w[ifr];
			for (int ih = 0; ih < hy.dt.Nh; ++ih)
				for (int ip = 0; ip < Np; ++ip) {
					const TComplex &c = pres(ih, ifr, ip);
					hy.dt.pots_dif[panelIb[ip]][panelId[ip]][ih][ifr] -= std::complex<double>(c.Im, -c.Re)/rho_w; // p = -iρωΦ ; Φ = [Im(p) - iRe(p)]/ρω
				}
		}
				
		hy.GetPotentialsIncident();		// Remove the incident from the diffraction potentials
		
		for (int ib = 0; ib < hy.dt.Nb; ++ib) {
			int nnp = hy.dt.msh[ib].dt.mesh.panels.size();
			for (int ip = 0; ip < nnp; ++ip) {
				for (int ih = 0; ih < hy.dt.Nh; ++ih)
					for (int ifr = 0; ifr < hy.dt.Nf; ++ifr)
						hy.dt.pots_dif[ib][ip][ih][ifr] -= hy.dt.pots_inc_bmr[ib][ip][ih][ifr];		
			}
		}
	}	
}

String Orca::GetErrorString() {
	if (!GetLastErrorString)
		return "";
	int len = GetLastErrorString(NULL);
	Buffer<wchar_t> rw((size_t)len);
	LPWSTR wcs = (LPWSTR)rw.begin();
	GetLastErrorString(wcs);
	return WideToString(wcs, len);
}

void Orca::throwError(String where, String errorString) {
	String str = errorString;
	if (errorString == "")
		str = GetErrorString();
	throw Exc(F("'%s': %s\n(BEMRosetta %s. Orca %s. File %s)", where, str, BEMRVersion(), DLLVersion(), FileVersion()));
}
	
#endif