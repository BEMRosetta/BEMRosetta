// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2020 - 2023, the BEMRosetta author and contributors
#ifndef _BEMRosetta_cl_orca_h_
#define _BEMRosetta_cl_orca_h_

#ifdef PLATFORM_WIN32
;
#pragma pack(push)
#pragma pack(1)

// Object type constants 
#define otNull 0
#define otGeneral 1
#define otEnvironment 3
#define otVessel 5
#define otLine 6
#define ot6DBuoy 7
#define ot3DBuoy 8
#define otWinch 9
#define otLink 10
#define otShape 11
#define otConstraint 12
#define otTurbine 13
#define otDragChain 14
#define otLineType 15
#define otClumpType 16
#define otWingType 17
#define otVesselType 18
#define otDragChainType 19
#define otFlexJointType 20
#define otStiffenerType 21
#define otFlexJoint 41
#define otAttachedBuoy 43
#define otFrictionCoefficients 47
#define otSolidFrictionCoefficients otFrictionCoefficients
#define otRayleighDampingCoefficients 48
#define otWakeModel 49
#define otPyModel 50
#define otLineContact 51
#define otCodeChecks 52
#define otShear7Data 53
#define otVIVAData 54
#define otSupportType 55
#define otMorisonElementType 57
#define otExpansionTable 58
#define otBrowserGroup 61
#define otMultiBodyGroup 62
#define otMultipleObjects 56
#define otDragCoefficient 1000
#define otAxialStiffness 1001
#define otBendingStiffness 1002
#define otBendingConnectionStiffness 1003
#define otWingOrientation 1004
#define otKinematicViscosity 1005
#define otFluidTemperature 1006
#define otCurrentSpeed 1007
#define otCurrentDirection 1008
#define otExternalFunction 1009
#define otHorizontalVariationFactor 1010
#define otLoadForce 1011
#define otLoadMoment 1012
#define otExpansionFactor 1013
#define otPayoutRate 1014
#define otWinchPayoutRate otPayoutRate 
#define otWinchTension 1015
#define otVerticalVariationFactor 1016
#define otTorsionalStiffness 1017
#define otMinimumBendRadius 1018
#define otLiftCoefficient 1019
#define otLiftCloseToSeabed 1020
#define otDragCloseToSeabed 1021
#define otDragAmplificationFactor 1022
#define otLineTypeDiameter 1023
#define otStressStrainRelationship 1024
#define otCoatingOrLining 1025
#define otContentsFlowVelocity 1026
#define otAddedMassRateOfChangeCloseToSurface 1027
#define otAddedMassCloseToSurface 1028
#define otContactStiffness 1029
#define otSupportsStiffness 1030
#define otConstraintTranslationalStiffness 1031
#define otConstraintRotationalStiffness 1032
#define otConstraintTranslationalDamping 1033
#define otConstraintRotationalDamping 1034
#define otAddedMassCloseToSeabed 1035
#define otSeabedTangentialResistance 1036

#define stInvalidHandle 19

// For GetModelState 
#define msReset 0
#define msCalculatingStatics 1
#define msInStaticState 2
#define msRunningSimulation 3
#define msSimulationStopped 4
#define msSimulationStoppedUnstable 5

// For TObjectExtra.LinePoint 
#define ptEndA 0
#define ptEndB 1
#define ptTouchdown 2
#define ptNodeNum 3
#define ptArcLength 4

/* Licence reconnection constants */
#define lrBegin 0
#define lrContinue 1
#define lrEnd 2

/* Diffraction output */
#define dotHeadings 					0
#define dotFrequencies 					1
#define dotAngularFrequencies 			2
#define dotPeriods 						3
#define dotPeriodsOrFrequencies 		4
#define dotHydrostaticResults 			5
#define dotAddedMass 					6
#define dotInfiniteFrequencyAddedMass 	7
#define dotDamping 						8
#define dotLoadRAOsHaskind 				9
#define dotLoadRAOsDiffraction 			10
#define dotDisplacementRAOs 			11
#define dotMeanDriftHeadingPairs 		12
#define dotQTFHeadingPairs 				13
#define dotQTFFrequencies 				14
#define dotQTFAngularFrequencies 		15
#define dotQTFPeriods 					16
#define dotQTFPeriodsOrFrequencies 		17
#define dotMeanDriftLoadPressureIntegration 18
#define dotMeanDriftLoadControlSurface 	19
#define dotFieldPointPressure 			20
#define dotFieldPointRAO 				21
#define dotFieldPointVelocity 			22
#define dotFieldPointRAOGradient 		23
#define dotPanelCount 					24
#define dotPanelGeometry 				25
#define dotPanelPressure 				26
#define dotPanelVelocity 				27
#define dotQuadraticLoadFromPressureIntegration 28
#define dotQuadraticLoadFromControlSurface 29
#define dotDirectPotentialLoad 			30
#define dotIndirectPotentialLoad 		31
#define dotExtraRollDamping 			32
#define dotRollDampingPercentCritical 	33
#define dotPanelPressureDiffraction 	34
#define dotPanelPressureRadiation 		35
#define dotPanelVelocityDiffraction 	36
#define dotPanelVelocityRadiation 		37
#define dotMeanDriftLoadMomentumConservation 38

/* For C_GetDataType */
#define dtDouble 0
#define dtInteger 1
#define dtString 2
#define dtVariable 3
#define dtIntegerIndex 4
#define dtBoolean 5

/* For C_GetDiffractionState */
#define dsReset 0
#define dsCalculating 1
#define dsCalculationComplete 2

struct TORCAHANDLEImpl;
typedef struct TORCAHANDLEImpl *THHANDLE;

typedef double TVector[3];
typedef double TVector2[2];
typedef double TVector6[6];
typedef TVector TMatrix[3];
typedef TVector2 TMatrix2[2];
typedef TVector6 TMatrix6[6];

typedef wchar_t TDLLVersionW[16];

typedef struct {
    double Re;
    double Im;
} TComplex;

typedef TVector TPanel[4];

typedef struct {
    double Volume;
    TVector CentreOfBuoyancy;
    double Mass;
    TVector CentreOfMass;
    TMatrix6 RestoringMatrix;
    TMatrix6 InertiaMatrix;
    double Awp;
    double Lxx;
    double Lyy;
    double Lxy;
    TVector2 CentreOfFloatation;
    TVector MeanHydrostaticForce;
    TVector MeanHydrostaticMoment;
} TDiffractionBodyHydrostaticInfo_1_5;

typedef struct {
    double Volume;
    TVector CentreOfBuoyancy;
    double Mass;
    TVector CentreOfMass;
    TMatrix6 RestoringMatrix;
    TMatrix6 InertiaMatrix;
    double Awp;
    double Lxx;
    double Lyy;
    double Lxy;
    TVector2 CentreOfFloatation;
    TVector MeanHydrostaticForce;
    TVector MeanHydrostaticMoment;
    TVector Position;
} TDiffractionBodyHydrostaticInfo_1_6;

typedef struct {
    int ObjectId;
    TPanel Vertices;
    TVector Centroid;
    TVector Normal;
    double Area;
} TDiffractionPanelGeometry_1_5;

typedef struct {
    int ObjectId;
    TPanel Vertices;
    TVector Centroid;
    TVector Normal;
    double Area;
    int MeshFilePanelIndex;
    int PanelType;
} TDiffractionPanelGeometry_1_6;

typedef wchar_t TObjectName[50];
typedef struct {
    THHANDLE ObjectHandle;
    int ObjectType;
    TObjectName ObjectName;
} TObjectInfo;

typedef struct {
    int Size;
    TVector EnvironmentPos;
    int LinePoint;
    int NodeNum;
    double ArcLength;
    int RadialPos;
    double Theta;
    LPCWSTR WingName;
    LPCWSTR ClearanceLineName;
    int WinchConnectionPoint;
    TVector RigidBodyPos;
    LPCWSTR ExternalResultText;
    LPCWSTR DisturbanceVesselName;
    int SupportIndex;
    LPCWSTR SupportedLineName;
    int BladeIndex;
    int ElementIndex;
    double SeaSurfaceScalingFactor;
} TObjectExtra2;

typedef struct {
	int Size;
	int VarID;
	LPCWSTR lpVarName;
	LPCWSTR lpVarUnits;
	LPCWSTR lpFullName;
	THHANDLE ObjectHandle;
} TVarInfo;

typedef void (__stdcall *TProgressHandlerProc)(THHANDLE, LPCWSTR, int *);
typedef void (__stdcall *TSimulationHandlerProc)(THHANDLE handle, double SimulationTime, double SimulationStart, double SimulationStop, int *);
typedef void (__stdcall *TEnumerateObjectsProc)(THHANDLE handle, const TObjectInfo*);
typedef void (__stdcall *TEnumerateVarsProc)(const TVarInfo *lpVarInfo);
typedef void (__stdcall *TLicenceNotFoundHandlerProc)(int, BOOL*, INT_PTR*);

typedef struct {
	int Size;
	BOOL EnableAutoSave;
	int AutoSaveIntervalMinutes;
	LPCTSTR AutoSaveFileName;
} TRunSimulationParameters;

typedef struct {
	int PeriodNum;
	int Unused;
	double FromTime;
	double ToTime;
} TPeriod;

#define pnSpecifiedPeriod 	 32001
#define pnLatestWave 		 32002
#define pnWholeSimulation 	 32003
#define pnStaticState 		 32004
#define pnInstantaneousValue 32005

#define rtTimeHistory 0

#endif
class Orca {
public:
#ifdef PLATFORM_WIN32
	~Orca();
	
	bool InitDll(String _dllFile);
	
	int GetDiffractionOutput(THHANDLE handle, int OutputType, int *lpOutputSize, void *lpOutput);
	
	bool InitNewest();
	bool InitFile(String filename);
	
	bool IsLoaded()	{return dll;}

	static void __stdcall DiffractionHandlerProc(THHANDLE handle, LPCWSTR lpProgress, BOOL *lpCancel);
	static void __stdcall StaticsHandlerProc(THHANDLE handle, LPCWSTR lpProgress, BOOL *lpCancel);
	static void __stdcall LicenceNotFoundHandler(int action, BOOL *lpAttemptReconnection, INT_PTR *lpData);
	
	static int deltaLogSimulation;
	
	static void __stdcall SimulationHandlerProc(THHANDLE handle, double simulationTime, double simulationStart, double simulationStop, BOOL *lpCancel);

	static VectorMap<int, String> objectTypes;
	static VectorMap<int, String> state;
	
	struct Object {
		int type;
		String typeName;
		String name;
		THHANDLE handle;
	};
	
	static UVector<int> objTypes;
	static UVector<String> objNames;
	static UVector<THHANDLE> objHandles;
	
	static void __stdcall EnumerateObjectsProc(THHANDLE handle, const TObjectInfo *info);
	
	static int actualBlade;
	static UVector<int> varIDs, varBlades;
	static UVector<String> varNames, varFullNames, varUnits;
	
	static void __stdcall EnumerateVarsProc(const TVarInfo *lpVarInfo);
	
	String GetErrorString(); 
	void throwError(String where, String errorString = Null);
	
	enum OrcaAvailable {AVAILABLE = 1, NOT_AVAILABLE = -1, NOT_INSTALLED = -2};
	int IsAvailable() {
		if (!dll && !InitNewest())
			return NOT_INSTALLED;
			
		THHANDLE test;
		int status;	
		CreateDiffraction(&test, &status);
		if (status != 0)
			return NOT_AVAILABLE;
		DestroyDiffraction(test, &status);
		if (status != 0)
			return NOT_AVAILABLE;
		return AVAILABLE;
	}
	
	void LoadFlex(String owryml) {
		if (!InitFile(owryml))
			throw Exc("OrcaFlex not installed or OrcFxAPI.dll not found");
		
		int status;
		LPCWSTR wcs;
		
		if (flex) {
			DestroyModel(flex, &status);
			if (status != 0)
				throwError("LoadFlex DestroyModel");
		}		
		
		CreateModel(&flex, 0, &status);
		if (status != 0)
			throwError("LoadFlex CreateModel: No license available");
		
		if (!StringToWide(owryml, wcs))
			throwError("LoadFlex StringToWide LoadData");
		LoadData(flex, wcs, &status);
		if (status != 0)
			throwError("LoadFlex LoadData");
			
		fileVersion = FileVersion(owryml);
		BEM::Print(F("\nFile version: %s", fileVersion));		
	}
	
	void SaveFlex(String owryml) {
		if (!InitFile(owryml))
			throw Exc("OrcaFlexFlex OrcFxAPI.dll not loaded");
		
		int status;
		LPCWSTR wcs;
					
		if (!StringToWide(owryml, wcs))
			throwError("StringToWide SaveData");
		SaveData(flex, wcs, &status);
		if (status != 0)
			throwError("SaveData");
	}
	
	void RunFlex(String to, bool &saved) {
		saved = false;
		
		if (!flex) 
			throwError("RunFlex");	
		
		int status;
		
		RegisterLicenceNotFoundHandler(LicenceNotFoundHandler, &status);
		if (status != 0)
			throwError("RunFlex RegisterLicenceNotFoundHandler");		
		
		startCalc = lastLog = Null;
		noLicenseTime = 0;
		
		CalculateStatics(flex, StaticsHandlerProc, &status);
		if (status != 0)
			throwError("RunFlex CalculateStatics");	
		
		RunSimulation(flex, SimulationHandlerProc, NULL, &status);
		
		WhenPrint(GetFlexSimState(GetModelState()));
		
		if (!IsNull(to) && !IsNull(startCalc)) {
			SaveFlexSim(to);
			saved = true;
		}
		
		if (status != 0)		// The status of previous RunSimulation()
			throwError("RunFlex RunSimulation");	
	}
	
	void SaveFlexSim(String owryml) {
		if (!flex) 
			throwError("SaveFlexSim");	
			
		int status;
		LPCWSTR wcs;
					
		if (!StringToWide(owryml, wcs))
			throwError("SaveFlexSim StringToWide");
		SaveSimulation(flex, wcs, &status);
		if (status != 0)
			throwError("SaveFlexSim SaveSimulation");		
	}

	void LoadFlexSim(String sim) {
		if (!InitFile(sim))
			throw Exc("OrcaFlex not installed or OrcFxAPI.dll not found");
		
		int status;
		LPCWSTR wcs;
		
		if (flex) {
			DestroyModel(flex, &status);
			if (status != 0)
				throwError("LoadFlexSim");
		}
			
		CreateModel(&flex, 0, &status);
		if (status != 0)
			throwError("LoadFlexSim CreateModel: No license available");
						
		if (!StringToWide(sim, wcs))
			throwError("LoadSimulation StringToWide");
		LoadSimulation(flex, wcs, &status);
		if (status != 0)
			throwError("LoadFlexSim LoadSimulation");		
	}
	
	String GetFlexSimObjectString(int idType) {
		int id = objectTypes.Find(idType);	
		if (id >= 0)
			return objectTypes[id];
		else
			return "UNKNOWN";
	}

	String GetFlexSimState(int idState) {
		int id = state.Find(idState);	
		if (id >= 0)
			return state[id];
		else
			return "UNKNOWN";
	}
		
	void GetFlexSimObjects() {
		if (!flex) 
			throwError("GetFlexSimObjects");	
		
		int status;
		int num;
		
		objTypes.Clear();
		objNames.Clear();
		objHandles.Clear();
		EnumerateObjects(flex, EnumerateObjectsProc, &num, &status);
		if (status != 0)
			throwError("GetFlexSimObjects");	
	};
	
	void GetFlexSimVariables(THHANDLE objHandle, int objType, String name, UVector<int> &IDs, UVector<String> &names, UVector<String> &fullNames, UVector<String> &units) {
		if (!flex) 
			throwError("GetFlexSimVariables");	
		
		int status;
		
		TObjectExtra2 objectextra = {};
		objectextra.Size = sizeof(TObjectExtra2);
		
		int ResultType = rtTimeHistory;
		int lpNumberOfVars = -1;
		
		varIDs.Clear();
		varBlades.Clear();
		varNames.Clear();
		varFullNames.Clear();
		varUnits.Clear();
		actualBlade = -1;
		
		EnumerateVars2(objHandle, &objectextra, ResultType, EnumerateVarsProc, &lpNumberOfVars, &status);
		if (status == stInvalidHandle)
			return;
		if (status != 0) 
			throwError(F("GetFlexSimVariables.EnumerateVars2 (type: %d name: %s)", objType, name));		
		
		if (objType == otTurbine) {		// Adds the parameters related with each blade
			int from = varNames.size();
			for (int ib = 1; ib <= 3; ++ ib) {
				objectextra.BladeIndex = actualBlade = ib;
				EnumerateVars2(objHandle, &objectextra, ResultType, EnumerateVarsProc, &lpNumberOfVars, &status);
				if (status != 0)
					throwError("GetFlexSimVariables.EnumerateVars2 Turbine");		
				for (int i = from; i < varNames.size(); ++i) {
					varNames[i] = varNames[i] + F("|Blade|%d", ib);
					varFullNames[i] = varFullNames[i] + F("|Blade|%d", ib);
				}
				from = varNames.size();
			}
		}
		IDs = pick(varIDs);
		names = pick(varNames);
		fullNames = pick(varFullNames);
		units = pick(varUnits);
	}

	UVector<String> GetFlexSimVariablesList() {
		GetFlexSimObjects();
		
		UVector<String> ret;
		for (int i = 0; i < objHandles.size(); ++i) {
			if (objTypes[i] < 1000) {
				UVector<int> IDs;
				UVector<String> vnames, fullNames, units;
				GetFlexSimVariables(objHandles[i], objTypes[i], objNames[i], IDs, vnames, fullNames, units);
				for (const String &n : vnames)
					ret << F("%s/%s", objNames[i], n);
			}
		}
		return ret;
	}

	void GetFlexSimVar(THHANDLE objHandle, int objType, int varId, const Value3D &centre,
					UVector<String> &linePoint, VectorXd &data) {
		if (!flex) 
			throwError("GetFlexSimVar");	
		
		int status;
		
		TPeriod period = {};
		period.PeriodNum = pnWholeSimulation;
		
		int numS = GetNumOfSamples(flex, &period, &status);
		if (status != 0)
			throwError("GetFlexSimVar.GetNumOfSamples");
		
		TObjectExtra2 objectExtra = {};
		
		objectExtra.Size = sizeof(TObjectExtra2);
		objectExtra.DisturbanceVesselName = NULL;
		if (objType == otEnvironment) {
			objectExtra.EnvironmentPos[0] = centre.x;
			objectExtra.EnvironmentPos[1] = centre.y;
			objectExtra.EnvironmentPos[2] = centre.z;
		} else if (objType == otVessel || objType == ot6DBuoy) {
			objectExtra.RigidBodyPos[0] = centre.x;
			objectExtra.RigidBodyPos[1] = centre.y;
			objectExtra.RigidBodyPos[2] = centre.z;
		}
		if (linePoint.size() > 0) {
			if (linePoint[0] == "EndA")
				objectExtra.LinePoint = ptEndA;
			else if (linePoint[0] == "EndB")
				objectExtra.LinePoint = ptEndB;
			else if (linePoint[0] == "Touchdown")
				objectExtra.LinePoint = ptTouchdown;
			else if (linePoint[0] == "Node") {
				objectExtra.LinePoint = ptNodeNum;
				if (linePoint.size() != 2)
					throwError("GetFlexSimVar Node number not found");
				int num = ScanInt(linePoint[1]);
				if (IsNull(num) || num < 0 || num > 10000)
					throwError(F("GetFlexSimVar Invalid node number %s", linePoint[1]));
				objectExtra.NodeNum = num;
			} else if (linePoint[0] == "ArcLength") {
				objectExtra.LinePoint = ptArcLength;
				if (linePoint.size() != 2)
					throwError("GetFlexSimVar Arc length not found");
				double len = ScanDouble(linePoint[1]);
				if (IsNull(len) || len < 0 || len > 10000)
					throwError(F("GetFlexSimVar Invalid arc length %s", linePoint[1]));
				objectExtra.ArcLength = len;
			} else if (linePoint[0] == "Blade") {	
				if (linePoint.size() != 2)
					throwError("GetFlexSimVar Blade number not found");
				int num = ScanInt(linePoint[1]);
				if (IsNull(num) || num < 1 || num > 3)
					throwError(F("GetFlexSimVar Invalid blade number %s", linePoint[1]));
				objectExtra.BladeIndex = num;
			} else
				throwError(F("GetFlexSimVar Invalid option %s", linePoint[0]));
		}
		
		data.resize(numS);
		GetTimeHistory2(objHandle, &objectExtra, &period, varId, data.data(), &status);
		if (status != 0)
			throwError("GetFlexSimVar.GetTimeHistory2");		
	}
	
	void GetFlexSimVar(String name, const Value3D &centre, String &unit, int &objType, VectorXd &data) {
		UVector<String> sp = Split(name, "\\");
		if (sp.size() < 2 || sp.size() > 4)
			throwError(F("GetFlexSimVar incorrect variable Name %s", name));
		
		String object = sp[0];
		String var = sp[1];
		sp.Remove(0, 2);
		UVector<String> &linePoint = sp;
		if (linePoint.size() == 2 && linePoint[0] == "Blade")
			var << F("|Blade|%s", linePoint[1]);
		
		GetFlexSimObjects();
		
		THHANDLE objHandle = 0;
		for (int i = 0; i < objNames.size(); ++i) {
			if (objNames[i] == object) {
				objHandle = objHandles[i];
				objType = objTypes[i];
				break;
			}
		}
		if (objHandle == 0)
			throwError(F("GetFlexSimVar object '%s' not found", object));
		
		int varId = -1;
		UVector<int> IDs;
		UVector<String> names, fullNames, units;
		GetFlexSimVariables(objHandle, objType, name, IDs, names, fullNames, units);
		for (int i = 0; i < names.size(); ++i) {
			if (names[i] == var) {
				varId = IDs[i];
				unit = units[i];
				break;
			}
		}
		if (varId == -1)
			throwError(F("GetFlexSimVar variable '%s' not found", name));
		
		GetFlexSimVar(objHandle, objType, varId, centre, linePoint, data); 
	}
	
	int GetModelState() {
		if (!flex) 
			throwError("GetFlexSimVar");	
		
		int status, istate;
		CGetModelState(flex, &istate, &status);
		if (status != 0)
			throwError("GetModelState");
		
		return istate;
	}
	
	String GetStatusString(int idState) {
		int id = state.Find(idState);	
		if (id >= 0)
			return state[id];
		else
			return "UNKNOWN";
	}
	
	void LoadWave(String owdyml) {
		if (!InitFile(owdyml))
			throw Exc("OrcaFlex not installed or OrcFxAPI.dll not found");
			
		if (!wave) {
			int status;	
			CreateDiffraction(&wave, &status);
			if (status != 0)
				throwError("CreateDiffraction: No license available");
		}
		
		int status;
		LPCWSTR wcs;
		
		if (!StringToWide(owdyml, wcs))
			throwError("StringToWide LoadDiffractionData");
		LoadDiffractionData(wave, wcs, &status);
		if (status != 0)
			throwError("LoadWave.LoadDiffractionData");	
			
		String owd = ForceExtSafer(owdyml, ".owd");
		
		if (!StringToWide(owd, wcs))
			throwError("StringToWide LoadDiffractionData SaveDiffractionData");
		SaveDiffractionData(wave, wcs, &status);
		if (status != 0)
			throwError("LoadWave.SaveDiffractionData");
		
		fileVersion = FileVersion(owdyml);
		BEM::Print(F("\nFile version: %s", fileVersion));	
	}
		
	void RunWave() {
		if (!wave) {
			int status;
			CreateDiffraction(&wave, &status);
			if (status != 0)
				throwError("CreateDiffraction");
		}
		
		int status;
		startCalc = GetSysTime();
		noLicenseTime = 0;
		
		CalculateDiffraction(wave, DiffractionHandlerProc, &status);
		if (status != 0)
			throwError("CalculateDiffraction");	
	}

	void LoadWaveResults(String owr) {
		if (!InitFile(owr))
			throw Exc("OrcaFlex not installed or OrcFxAPI.dll not found");
		
		if (!wave) {
			int status;
			CreateDiffraction(&wave, &status);
			if (status != 0)
				throwError("CreateDiffraction");
		}
		
		int status;
		LPCWSTR wcs;		

		owr = ForceExtSafer(owr, ".owr");
		
		if (!StringToWide(owr, wcs))
			throwError("StringToWide SaveData");

		String errorStr;
		int numTry = numTries;
		do {
			LoadDiffractionResults(wave, wcs, &status);
			if (status == 0)
				break;
			errorStr = GetErrorString();
			if (errorStr.Find("license") < 0)
				break;
			numTry--;
			Sleep(200);
			errorStr.Clear();
		} while (numTry > 0);
		if (!errorStr.IsEmpty())
			throw Exc(errorStr);
		
		fileVersion = FileVersion(owr);
		BEM::Print(F("\nFile version: %s", fileVersion));
	}

	void SaveWaveResults(String owryml) {
		if (!wave) 
			throw Exc("No wave data loaded");
		
		int status;
		LPCWSTR wcs;
		
		String owr = ForceExtSafer(owryml, ".owr");
		
		if (!StringToWide(owr, wcs))
			throwError("StringToWide SaveData");
		SaveDiffractionResults(wave, wcs, &status);
		if (status != 0)
			throwError("SaveDiffractionResults");		
		
		if (GetFileExt(owryml) == ".yml") {
			THHANDLE temp;
			
			CreateModel(&temp, 0, &status);
			if (status != 0)
				throwError("CreateModel");
			
			if (!StringToWide(owr, wcs))
				throwError("StringToWide LoadData");
			LoadData(temp, wcs, &status);
			if (status != 0)
				throwError("LoadData");	
			
			if (!StringToWide(owryml, wcs))
				throwError("StringToWide SaveData");
			SaveData(temp, wcs, &status);
			if (status != 0)
				throwError("SaveData");
			
			DestroyModel(temp, &status);
			if (status != 0)
				throwError("DestroyModel");
		}
	}
	
	void LoadParameters(Hydro &hy, const Value3D &pos);
	
	void SetThreadCount(int nth) {
		int status;
		
		if (!wave) {
			if (!InitNewest())
				throw Exc("OrcaFlex not installed or OrcFxAPI.dll not found");
			CreateDiffraction(&wave, &status);
			if (status != 0)
				throwError("CreateDiffraction");
		}
		SetModelThreadCount(wave, nth, &status);
		if (status != 0)
			throwError("SetThreadCount");		
	}

	int GetThreadCount() {
		int status;
		if (!wave) {
			if (!InitNewest())
				throw Exc("OrcaFlex not installed or OrcFxAPI.dll not found");
			CreateDiffraction(&wave, &status);
			if (status != 0)
				throwError("CreateDiffraction");
		}
		int nth = GetModelThreadCount(wave, &status);
		if (status != 0)
			throwError("GetThreadCount");	
			
		return nth;	
	}
	
	void SaveCsv(String file, const UVector<String> &_parameters, const UArray<Value3D> &_centres, String sep) {
		if (_parameters.IsEmpty())
			return;
		String dec = ".", decParam = ",";
		if (sep.IsEmpty())
			sep = ";";	
		else if (sep == ".")
			dec = ",";
		else if (sep == ",")
			decParam = ";";
		
		auto SetDec = [dec=dec](String str)->String {
			if (dec == ",")
				str.Replace(".", ",");
			return str;
		};	
			
		UVector<String> parameters = clone(_parameters);
		UArray<Value3D> centres = clone(_centres);
		if (parameters[0] != "General\\Time") {
			parameters.Insert(0, "General\\Time");
			centres.Insert(0, Value3D(0, 0, 0));
		}
		
		UVector<String> units(parameters.size());
		UArray<VectorXd> datas(parameters.size());
		for (int i = 0; i < parameters.size(); ++i) {
			String unit;
			int objType;
			VectorXd data;
			GetFlexSimVar(parameters[i], centres[i], unit, objType, data);	
			units[i] = unit;
			datas[i] = pick(data);
			if (objType ==  otEnvironment || objType == otVessel || objType == ot6DBuoy)
				parameters[i] << F("(%s%s%s%s%s)", 
						SetDec(FDS(centres[i].x, 5)), decParam, SetDec(FDS(centres[i].y, 5)), decParam, SetDec(FDS(centres[i].z, 5))); 
		}
		
		FileOut out(file);
		if (!out.IsOpen())
			throw Exc(F(t_("Impossible to open '%s'"), file));
		
		for (int i = 0; i < parameters.size(); ++i) {
			if (i > 0)
				out << sep;
			String p = parameters[i];
			p.Replace("(", "_");
			p.Replace(")", "_");
			p.Replace(";", "_");
			p.Replace(" ", "_");
			p.Replace("-", "m");
			p.Replace(".", "p");
			while (p.EndsWith("_"))
				p.Remove(p.GetCount()-1, 1);
			out << p << " [" << units[i] << "]";
		}
		out << "\n";
		for (int idtime = 0; idtime < datas[0].size(); ++idtime) {
			if (idtime > 0)
				out << "\n";
			for (int idparam = 0; idparam < parameters.size(); ++idparam) {
				if (idparam > 0)
					out << sep;
				if (datas[idparam].size() > idtime)
					out << SetDec(FDS(datas[idparam][idtime], 10, true));
			}
		}
	}
	
	bool IsWaveLoaded() {return wave;}
	bool IsFlexLoaded() {return flex;}

#endif	

	static const char * BEMRVersion() {return "11.6a";}

#ifdef PLATFORM_WIN32
	String DLLVersion()				{return dllVersion;}
	String FileVersion(String filename);
	String FileVersion()			{return fileVersion;}
	
	void SetNumTries(int num)		{numTries = num;}
		
	String GetDLLPath() const		{return dllFile;}	
	static Function<bool(String)> WhenPrint;
	static Time startCalc, lastLog, beginNoLicense;
	static int64 noLicenseTime;
	
private:
	Dl dll;
	String dllFile;
	int numTries = 10;
	
	THHANDLE wave = 0;
	THHANDLE flex = 0;
	
	String dllVersion;
	String fileVersion;
	
	String FileVersionBin(String filename);
	String FileVersionYml(String filename);
	
	static String GetVersionString(String version);
	static double GetVersionNumber(String version);
	bool InitVersion(String version);
		
	void (*CreateModel)(THHANDLE *handle, HWND hCaller, int *status);
	void (*DestroyModel)(THHANDLE handle, int *status);
	void (*LoadData)(THHANDLE handle, LPCWSTR wcs, int *status);
	void (*SaveData)(THHANDLE handle, LPCWSTR wcs, int *status);
	
	void (*CreateDiffraction)(THHANDLE *handle, int *status);
	void (*DestroyDiffraction)(THHANDLE handle, int *status);
	void (*LoadDiffractionData)(THHANDLE handle, LPCWSTR wcs, int *status);
	void (*SaveDiffractionData)(THHANDLE handle, LPCWSTR wcs, int *status);
	void (*CalculateDiffraction)(THHANDLE handle, TProgressHandlerProc proc, int *status);
	void (*LoadDiffractionResults)(THHANDLE handle, LPCWSTR wcs, int *status);
	void (*SaveDiffractionResults)(THHANDLE handle, LPCWSTR wcs, int *status);
	void (*TranslateDiffractionOutput)(THHANDLE handle, int OutputType, int OutputSize, void *lpOutput, const TVector *lpReportingOrigins, int *status);
	void (*RunSimulation)(THHANDLE handle, TSimulationHandlerProc proc, const TRunSimulationParameters *par, int *status);
	void (*CalculateStatics)(THHANDLE handle, TProgressHandlerProc proc, int *status);
	void (*LoadSimulation)(THHANDLE handle, LPCWSTR wcs, int *status);
	void (*SaveSimulation)(THHANDLE handle, LPCWSTR wcs, int *status);
	void (*GetTimeHistory2)(THHANDLE handle, void *nil, const TPeriod *period, int varID, double *lpValues, int *status);	
	void (*GetVarID)(THHANDLE handle, LPCWSTR wcs, int *lpVarID, int *status);
	int  (*GetNumOfSamples)(THHANDLE handle, const TPeriod *lpPeriod, int *status);
	void (*EnumerateObjects)(THHANDLE handle, TEnumerateObjectsProc proc, int *lpNumOfObjects, int *status);
	void (*EnumerateVars2)(THHANDLE handle, const TObjectExtra2 *lpObjectextra, int ResultType, TEnumerateVarsProc EnumerateVarsProc,
					int *lpNumberOfVars, int *status);
	void (*ObjectCalled)(THHANDLE handle, LPCWSTR lpObjectName, TObjectInfo *lpObjectInfo, int *status);
	void (*CGetModelState)(THHANDLE handle, int *lpModelState, int *status);
	
	void (*SetModelThreadCount)(THHANDLE handle, int threadCount, int *status);
	int (*GetModelThreadCount)(THHANDLE handle, int *status);
	
	void (*GetDiffractionOutput0)(THHANDLE handle, int OutputType, int *lpOutputSize, void *lpOutput, int *lpStatus);
	void (*GetDiffractionState)(THHANDLE handle, int *state, int *lpStatus);

	void (*GetDataType_)(THHANDLE handle, LPCWSTR name, int *lpType, int *status);
	void (*GetDataRowCount_)(THHANDLE handle, LPCWSTR name, int *lpCount, int *status);
	void (*GetDataInteger)(THHANDLE handle, LPCWSTR name, int index, int *lpData, int *status);
	void (*GetDataDouble)(THHANDLE handle, LPCWSTR name, int index, double *lpData, int *status);
	int (*GetDataString)(THHANDLE handle, LPCWSTR name, int index, LPCWSTR lpData, int *status);
	
	int GetDataType(THHANDLE handle, const wchar_t *name);
	int GetDataRowCount(THHANDLE handle, const wchar_t *name);
	int GetInt(THHANDLE handle, const wchar_t *name, int id = -1);
	double GetDouble(THHANDLE handle, const wchar_t *name, int id = -1);
	String GetString(THHANDLE handle, const wchar_t *name, int id = -1);
	
	void (*SetDataInteger)(THHANDLE handle, LPCWSTR name, int index, int data, int *status);
	void (*SetDataDouble)(THHANDLE handle, LPCWSTR name, int index, double data, int *status);
	int (*SetDataString)(THHANDLE handle, LPCWSTR name, int index, LPCWSTR lpData, int *status);	
	void SetInt(THHANDLE handle, const wchar_t *name, int val, int id = -1);
	void SetDouble(THHANDLE handle, const wchar_t *name, double val, int id = -1);
	void SetString(THHANDLE handle, const wchar_t *name, const String &val, int id = -1);
		
	template <class T>
	void LoadDiffractionBodyHydrostatic(Hydro &hy, int sz, const OrcaFactors &factor, const Value3D &c0) {
		Buffer<T> bodies(hy.dt.Nb);
		if (GetDiffractionOutput(wave, dotHydrostaticResults, &sz, bodies.begin()))
			throwError("Load dotHydrostaticResults 2");
		
		hy.dt.msh.SetCount(hy.dt.Nb);
		for (int ib = 0; ib < hy.dt.Nb; ++ib) {
			hy.dt.msh[ib].dt.C.resize(6, 6);
			hy.dt.msh[ib].dt.M.resize(6, 6);
			
			const T &b = bodies[ib];
			
			hy.dt.msh[ib].dt.Vo = b.Volume*factor.len*factor.len*factor.len;
			for (int idf = 0; idf < 3; ++idf) {
				hy.dt.msh[ib].dt.cb[idf] = b.CentreOfBuoyancy[idf]*factor.len;
				hy.dt.msh[ib].dt.cg[idf] = b.CentreOfMass[idf]*factor.len;
			}
			for (int r = 0; r < 6; ++r) {
				for (int c = 0; c < 6; ++c) {
					hy.dt.msh[ib].dt.C(r, c) = b.RestoringMatrix[r][c]*factor.K(r, c);
					hy.dt.msh[ib].dt.M(r, c) = b.InertiaMatrix[r][c]*factor.M(r, c);
				}
			}
			if (!IsNull(c0)) 
				Surface::TranslateInertia66(hy.dt.msh[ib].dt.M, hy.dt.msh[ib].dt.cg, Value3D(0,0,0), c0);
			
			hy.dt.msh[ib].dt.name = FormatInt(ib+1);
			hy.dt.msh[ib].dt.SetCode(Body::ORCA_OWR);
			
			if constexpr (std::is_same_v<T, TDiffractionBodyHydrostaticInfo_1_6>) {
				for (int i = 0; i < 3;++i)
					hy.dt.msh[ib].dt.c0[i] = b.Position[i];
			}
		}
	}
	
	template <class T>
	void LoadDiffractionPanelGeometry(Hydro &hy, int sz, const OrcaFactors &factor, int Np, UVector<int> &panelId, UVector<int> &panelIb) {	
		Buffer<T> panels((size_t)Np);
		if (GetDiffractionOutput(wave, dotPanelGeometry, &sz, panels.begin()))
			throwError("Load dotPanelGeometry 2");
		
		for (int ip = 0; ip < Np; ++ip) {
			const T &pan = panels[ip];
			int ib = pan.ObjectId;
			
			if (ib < 0)		// Artificial damping lid not loaded
				continue;
			
			Panel &p = hy.dt.msh[ib].dt.mesh.panels.Add();
			panelId[ip] = hy.dt.msh[ib].dt.mesh.panels.size()-1;
			panelIb[ip] = ib;
			for (int i = 0; i < 4; ++i) {
				const TVector &v0 = pan.Vertices[i];
				
				if (i == 3 && std::isnan(v0[0]))
					p.id[i] = p.id[0];
				else {
					Value3D pnt(v0[0]*factor.len, v0[1]*factor.len, v0[2]*factor.len);
					p.id[i] = FindAdd(hy.dt.msh[ib].dt.mesh.nodes, pnt);
				}
			}
		}
	}

	void (*RegisterLicenceNotFoundHandler)(TLicenceNotFoundHandlerProc handler, int *lpStatus);
	
	int (*GetLastErrorString)(LPCWSTR wcs) = nullptr;
	
	void (*FinaliseLibrary)(int *status) = nullptr;
#endif
};
#ifdef PLATFORM_WIN32
#pragma pack(pop)

#endif
#endif