using UNIMI.optimizer;
using source.data;
using runner;
using runner.data;
using MathNet.Numerics.Distributions;
using System.Text.Json;

#region read the configuration file (pixelConfig.config)
string fileName = args.Length > 0 ? args[0] : "MasThingConfig.json";

Console.WriteLine("CONFIG FILE: {0}", fileName);

string jsonString = File.ReadAllText(fileName);
var config = JsonSerializer.Deserialize<root>(jsonString);

if (config?.settings == null)
{
    throw new Exception("Invalid configuration file: missing settings");
}

//switch between calibration and validation
bool isCalibration = bool.Parse(config.settings.calibration);
string runningMode = "";
if (isCalibration) runningMode = "calibration"; else runningMode = "validation";

Console.WriteLine("RUNNING MODE: {0}", runningMode);

//set calibration variable
string calibrationVariable;
if (runningMode == "calibration") calibrationVariable = config.settings.calibrationVariable;
else calibrationVariable = "none";
string calibrationType = config.settings.calibrationType;
Console.WriteLine("CALIBRATION TYPE: {0}", calibrationType);

//set model version
string modelVersion = config.settings.modelVersion;
Console.WriteLine("MODEL VERSION: {0}", modelVersion);

//set start pixel and number of pixels (for calibration)
int startPixel = int.Parse(config.settings.startPixel);
int numberPixels = int.Parse(config.settings.numberPixels);
//set number of replicates
int numberReplicates = int.Parse(config.settings.numberReplicates);

//set georeferencing data
string georef = config.settings.georeferencingFile;

//set weather directory
var weatherDir = config.settings.weatherDirectory;
Console.WriteLine("WEATHER DIRECTORY: {0}", weatherDir);

//set simplex parameters
int numberSimplexes = int.Parse(config.settings.numberSimplexes);
int numberIterations = int.Parse(config.settings.numberIterations);

//set species
string species = config.settings.species;
Console.WriteLine("PLANT SPECIES: {0}", species);
//Console.ReadLine();

#endregion

#region read reference NDVI data

//instance of reference reader class
referenceReader referenceReader = new referenceReader();

//read reference data

var allPixels = new Dictionary<string, pixel>();
if (calibrationVariable == "phenology")
{
    allPixels = referenceReader.readReferenceData(@"files//referenceData//pixelsCalibration_pheno.csv");
}
else if (calibrationVariable == "pheno+seeds")
{
    // load seeds + ring data, then merge NDVI reference from the phenology file
    allPixels = referenceReader.readReferenceDataSeedsRing(@"files//referenceData//pixelsCalibrationSeeds_BAI.csv", !isCalibration);
    var phenoPixels = referenceReader.readReferenceData(@"files//referenceData//pixelsCalibration_pheno.csv");
    foreach (var id in allPixels.Keys)
    {
        if (phenoPixels.ContainsKey(id))
        {
            foreach (var kv in phenoPixels[id].dateNDVInorm)
            {
                if (!allPixels[id].dateNDVInorm.ContainsKey(kv.Key))
                    allPixels[id].dateNDVInorm.Add(kv.Key, kv.Value);
            }
        }
    }
    Console.WriteLine("[pheno+seeds] NDVI reference merged for {0} pixels",
        allPixels.Count(p => p.Value.dateNDVInorm.Count > 0));
}
else
{
    allPixels = referenceReader.readReferenceDataSeedsRing(@"files//referenceData//pixelsCalibrationSeeds_BAI.csv", !isCalibration);
}


#endregion

#region get all weather files
//message to console
Console.WriteLine("reading weather files....");
//optimizer class
optimizer optimizer = new optimizer();
optimizer.modelVersion = config.settings.modelVersion;

//read weather files
var weatherFiles = new DirectoryInfo(weatherDir).GetFiles();

// Convert FileInfo[] to List<string>
optimizer.allWeatherDataFiles = weatherFiles.Select(file => Path.GetFileName(file.FullName)).ToList();
optimizer.weatherDir = weatherDir;
#endregion

#region read MasThing parameter files

//list of already calibrated files
var calibratedFilesInfo = Directory.Exists("calibratedPixels") ? new DirectoryInfo(@"calibratedPixels").GetFiles() : new FileInfo[0];

// Convert FileInfo[] to List<string>
List<string> calibratedFiles = calibratedFilesInfo.Select(file => Path.GetFileNameWithoutExtension(file.FullName)).ToList();

//read parameter file with limits
paramReader paramReader = new paramReader();
string parametersFile = config.settings.parametersFile ?? @"files//parametersData//photothermalRequirements.csv";
optimizer.species_nameParam = paramReader.read(parametersFile, species);
Console.WriteLine("PARAMETER FILE: {0}", parametersFile);
Console.WriteLine("CALIBRATED PARAMETERS: {0}", string.Join(" ",
    optimizer.species_nameParam[species].Keys.Where(n => optimizer.species_nameParam[species][n].calibration != "")));
optimizer.objective = config.settings.objective ?? "original";
Console.WriteLine("OBJECTIVE FUNCTION: {0}", optimizer.objective);
optimizer.carbonFixes = (config.settings.carbonFixes ?? "false").ToLower() == "true";
bool fixedSeed = (config.settings.fixedSeed ?? "false").ToLower() == "true";
Console.WriteLine("CARBON FIXES: {0} | FIXED SEED: {1}", optimizer.carbonFixes, fixedSeed);
// stable seed (string.GetHashCode is randomised between runs in .NET): FNV-1a
int SeedFor(string key, int iSx)
{
    if (!fixedSeed) return 0;
    uint h = 2166136261;
    foreach (char c in key) { h ^= c; h *= 16777619; }
    return (int)(h % 900000) + 1 + 7919 * iSx;
}

//data structure to store calibrated parameters
Dictionary<string, float> paramCalibValue = new Dictionary<string, float>();
#endregion

//set start pixel and number of pixels (for calibration)
List<string> pixelsRun = config?.settings?.pixelsRun ?? new List<string>();

//set calibration variable
optimizer.calibrationVariable = calibrationVariable;
optimizer.calibrationType = calibrationType;

//set calibration/validation fraction from JSON (default 0.7 if absent)
optimizer.calibrationFraction = (config.settings.calibrationFraction != null)
    ? float.Parse(config.settings.calibrationFraction,
                  System.Globalization.CultureInfo.InvariantCulture)
    : 0.7f;

#region cross-validation settings
string cvScheme = config.settings.cvScheme ?? "none";
optimizer.cvScheme = cvScheme;
if (config.settings.cvNumberFolds != null) optimizer.cvNumberFolds = int.Parse(config.settings.cvNumberFolds);
if (config.settings.cvFirstYear != null) optimizer.cvFirstYear = int.Parse(config.settings.cvFirstYear);
if (config.settings.cvLastYear != null) optimizer.cvLastYear = int.Parse(config.settings.cvLastYear);
if (config.settings.cvCalibStart != null) optimizer.cvCalibStart = int.Parse(config.settings.cvCalibStart);
if (config.settings.cvCalibEnd != null) optimizer.cvCalibEnd = int.Parse(config.settings.cvCalibEnd);

// folds to run: 0 = no cross-validation (single run)
List<int> foldsToRun = new List<int> { 0 };
if (cvScheme == "block")
{
    string f = config.settings.cvFold ?? "all";
    foldsToRun = f == "all"
        ? Enumerable.Range(1, optimizer.cvNumberFolds).ToList()
        : new List<int> { int.Parse(f) };
}
if (cvScheme != "none" && calibrationType != "singleTree")
{
    throw new Exception("Cross-validation is implemented only for calibrationType = singleTree");
}
Console.WriteLine("CROSS-VALIDATION: {0} | folds: {1}", cvScheme, string.Join(" ", foldsToRun));

// tag, parameter folder and output root of a fold
string CvTag(int fold) => cvScheme == "block" ? $"block{optimizer.cvNumberFolds}_fold{fold}"
    : cvScheme == "period" ? $"period{optimizer.cvCalibStart}-{optimizer.cvCalibEnd}" : "";
string runRoot = config.settings.runRoot ?? "";
string BaseDir(int fold) => runRoot == ""
    ? (CvTag(fold) == "" ? "" : Path.Combine("cv", CvTag(fold)))
    : (CvTag(fold) == "" ? Path.Combine(runRoot, "full") : Path.Combine(runRoot, "cv", CvTag(fold)));
string ParamRoot(int fold) => Path.Combine(BaseDir(fold), "calibratedPixels");
optimizer.outputRoot = BaseDir(0);
Console.WriteLine("RUN ROOT: {0}", runRoot == "" ? "(working directory)" : runRoot);

// site-level phenology parameters from step 1 (fixed in step 2); missing file = error, never silent defaults
Dictionary<string, float> PhenoParams(string site)
{
    string dir = config.settings.phenologyParamDir ?? "";
    if (dir == "") return new Dictionary<string, float>();
    string s = site.Trim('"');
    string pref = Path.Combine(dir, $"calibParam_{s}_single_{modelVersion}.csv");
    string[] found = File.Exists(pref) ? new[] { pref }
        : (Directory.Exists(dir) ? Directory.GetFiles(dir, $"calibParam_{s}_single_*.csv") : new string[0]);
    if (found.Length == 0) throw new Exception($"phenology parameters for {s} not found in {dir}");
    var d = LoadCalibratedFile(found[0]);
    if (d.Count == 0) throw new Exception($"phenology parameter file {found[0]} is empty");
    return d;
}
// "all" calibration: step-1 phenology of each site applied per pixel (parameters not calibrated in this step)
void SetPhenoOverride(IEnumerable<string> sites)
{
    optimizer.pixelParamOverride.Clear();
    if ((config.settings.phenologyParamDir ?? "") == "") return;
    foreach (var site in sites)
    {
        var d = new Dictionary<string, float>();
        foreach (var kv in PhenoParams(site))
            if (optimizer.species_nameParam[species].ContainsKey(kv.Key)
                && optimizer.species_nameParam[species][kv.Key].calibration == "")
                d[kv.Key] = kv.Value;
        optimizer.pixelParamOverride[site] = d;
    }
    Console.WriteLine("phenology of step 1 applied per site ({0} sites)", optimizer.pixelParamOverride.Count);
}
// add the step-1 values of the parameters that are not calibrated in this step and are not already in the file
void MergePheno(Dictionary<string, float> target, string site)
{
    foreach (var kv in PhenoParams(site))
        if (!target.ContainsKey(kv.Key) && optimizer.species_nameParam[species].ContainsKey(kv.Key)
            && optimizer.species_nameParam[species][kv.Key].calibration == "")
            target[kv.Key] = kv.Value;
}
#endregion

#region pixel-level simulations
#region switch between calibration and validation
if (calibrationType == "single")
{
    if (isCalibration)
    {
        #region calibration

        #region define optimizer settings
        //optimizer instance
        MultiStartSimplex msx = new MultiStartSimplex();

        msx.NofSimplexes = numberSimplexes;// 19; //5;
        msx.Ftol = 0.001;
        msx.Itmax = numberIterations;// 999;
        #endregion

        #region loop over pixels
        foreach (var pixel in pixelsRun)
        {

            //get pixel ID
            string pixelID = pixel;

            // ── Load existing calibrated file (warm-start non-x params) ─────────
            string existingFilePath_single = Path.Combine(ParamRoot(0), calibrationVariable,
                $"calibParam_{pixelID.Trim('\"')}_{calibrationType}_{modelVersion}.csv");
            var existingCalibrated_single = LoadCalibratedFile(existingFilePath_single);
            MergePheno(existingCalibrated_single, pixelID);

            // Skip only if every x-parameter is already present in the file
            bool allXCalibrated_single = existingCalibrated_single.Count > 0 &&
                optimizer.species_nameParam[species].Keys
                    .Where(n => optimizer.species_nameParam[species][n].calibration != "")
                    .All(n => existingCalibrated_single.ContainsKey(n));
            if (allXCalibrated_single)
            {
                Console.WriteLine("pixel {0} already calibrated — skipping", pixelID);
                continue;
            }

            //message to console
            Console.WriteLine("pixel {0} start", pixelID);

            //set pixel to calibrate
            optimizer.idPixel = allPixels.Where(x => x.Key == pixelID).ToDictionary(p => p.Key, p => p.Value);

            #region define parameters settings for calibration
            //count parameters under calibration
            int paramCalibrated = 0;
            //loop over parameters
            foreach (var name in optimizer.species_nameParam[species].Keys)
            {
                //add parameter to calibration if calibration field is not empty (x)
                if (optimizer.species_nameParam[species][name].calibration != "") { paramCalibrated++; }
            }
            //set number of dimension in the matrix
            double[,] Limits = new double[paramCalibrated, 2];

            // Parameters out of calibration: use calibrated file value if present, else default
            Dictionary<string, float> param_outCalibration = new Dictionary<string, float>();
            int i = 0;
            foreach (var name in optimizer.species_nameParam[species].Keys)
            {
                if (optimizer.species_nameParam[species][name].calibration != "")
                {
                    Limits[i, 1] = optimizer.species_nameParam[species][name].maximum;
                    Limits[i, 0] = optimizer.species_nameParam[species][name].minimum;
                    i++;
                }
                else
                {
                    float val = existingCalibrated_single.ContainsKey(name)
                        ? existingCalibrated_single[name]
                        : optimizer.species_nameParam[species][name].value;
                    param_outCalibration.Add(name, val);
                }
            }
            double[,] results = new double[1, 1];
            #endregion

            //set optimizer calibration properties
            optimizer.species = species;
            optimizer.isCalibration = isCalibration;
            optimizer.param_outCalibration = param_outCalibration;
            //set pixel to calibrate

            //assign calibration/validation year split (reproducible random subset)
            optimizer.initializeCalibrationYears();

            // ── Equifinality loop: 1 simplex at a time ───────────────────
            optimizer.currentPixelID = pixelID;
            optimizer.currentTreeID = "";
            string logDir_single = Path.Combine(ParamRoot(0), calibrationVariable);
            optimizer.InitializeEvalLog(logDir_single);
            msx.NofSimplexes = 1;
            double bestObj_single = double.MaxValue;
            for (int iSx = 0; iSx < numberSimplexes; iSx++)
            {
                optimizer.currentSimplexID = iSx;
                double[,] sxResult;
                msx.Seed = SeedFor($"{pixelID.Trim('\"')}|site|{modelVersion}|{calibrationVariable}", iSx);
                msx.Multistart(optimizer, paramCalibrated, Limits, out sxResult);
                if (sxResult[0, paramCalibrated] < bestObj_single)
                {
                    bestObj_single = sxResult[0, paramCalibrated];
                    results = sxResult;
                }
            }
            optimizer.CloseEvalLog();
            // ─────────────────────────────────────────────────────────────

            //get calibrated parameters
            paramCalibValue = new Dictionary<string, float>();
            int count = 0;

            #region write calibrated parameters
            string header = "param, value";
            List<string> writeParam = new List<string>();
            writeParam.Add(header);
            foreach (var param in optimizer.species_nameParam[species].Keys)
            {
                if (optimizer.species_nameParam[species][param].calibration != "")
                {
                    // Write newly calibrated value
                    string line = param + "," + results[0, count].ToString(
                        System.Globalization.CultureInfo.InvariantCulture);
                    writeParam.Add(line);
                    paramCalibValue.Add(param, (float)results[0, count]);
                    count++;
                }
                else if (existingCalibrated_single.ContainsKey(param))
                {
                    // Preserve previously calibrated value for non-x parameter
                    writeParam.Add(param + "," + existingCalibrated_single[param].ToString(
                        System.Globalization.CultureInfo.InvariantCulture));
                }
            }

            //write calibrated parameters to file
            string dir = Path.Combine(ParamRoot(0), calibrationVariable);
            Directory.CreateDirectory(dir);
            string filePath = Path.Combine(
                dir,
                $"calibParam_{pixelID.Trim('\"')}_{calibrationType}_{modelVersion}.csv"
            );
            File.WriteAllLines(filePath, writeParam);
            #endregion

            //empty dictionary of dates and outputs objects
            var dateOutputs = new Dictionary<DateTime, output>();
            //execute model with calibrated parameters
            optimizer.oneShot(paramCalibValue, out dateOutputs);

            //message to console
            Console.WriteLine("pixel {0} calibrated", pixelID);

        }
        #endregion

        #endregion
    }
    else
    {
        #region single validation

        #region read reference file with georeferencing
        Dictionary<string, string> pixelCountry_single = new Dictionary<string, string>();
        StreamReader sr_single = new StreamReader(georef);
        sr_single.ReadLine();
        while (!sr_single.EndOfStream)
        {
            string[] gline = sr_single.ReadLine().Split(',');
            if (gline.Length > 6)
                pixelCountry_single[gline[0]] = gline[6];
        }
        sr_single.Close();
        #endregion

        Console.WriteLine("single validation loop starts...");

        #region loop over pixels
        foreach (var pixel in pixelsRun)
        {
            string pixelID = pixel;

            if (!allPixels.ContainsKey(pixelID))
            {
                Console.WriteLine("pixel {0} not found in reference data — skipping", pixelID);
                continue;
            }

            Console.WriteLine("pixel {0} start", pixelID);

            // load calibrated parameters for this pixel
            // use config calibrationVariable (e.g. "pheno+seeds"), not the runtime one ("none")
            string calibFilePath_single = Path.Combine(ParamRoot(0), config.settings.calibrationVariable,
                $"calibParam_{pixelID.Trim('\"')}_{calibrationType}_{modelVersion}.csv");
            paramCalibValue = LoadCalibratedFile(calibFilePath_single);
            if (paramCalibValue.Count > 0) MergePheno(paramCalibValue, pixelID);

            if (paramCalibValue.Count == 0)
            {
                Console.WriteLine("pixel {0}: no calibrated parameters found — skipping", pixelID);
                continue;
            }

            // parameters out of calibration: use calibrated file value if present, else default
            Dictionary<string, float> param_outCalibration_sv = new Dictionary<string, float>();
            foreach (var name in optimizer.species_nameParam[species].Keys)
            {
                if (optimizer.species_nameParam[species][name].calibration == "")
                {
                    float val = paramCalibValue.ContainsKey(name)
                        ? paramCalibValue[name]
                        : optimizer.species_nameParam[species][name].value;
                    param_outCalibration_sv.Add(name, val);
                }
            }

            // set optimizer properties
            optimizer.species = species;
            optimizer.isCalibration = isCalibration;
            optimizer.param_outCalibration = param_outCalibration_sv;
            optimizer.idPixel = allPixels.Where(x => x.Key == pixelID).ToDictionary(p => p.Key, p => p.Value);

            if (pixelCountry_single.ContainsKey(pixelID))
                optimizer.country = pixelCountry_single[pixelID];

            // run model in validation mode (writeOutputsValidation called automatically inside oneShot)
            var dateOutputs_sv = new Dictionary<DateTime, output>();
            optimizer.oneShot(paramCalibValue, out dateOutputs_sv);

            Console.WriteLine("pixel {0} done", pixelID);
        }
        #endregion

        #endregion
    }
}
else if (calibrationType == "singleTree")
{
    if (isCalibration)
    {
        #region singleTree calibration

        #region define optimizer settings
        MultiStartSimplex msx = new MultiStartSimplex();
        msx.NofSimplexes = numberSimplexes;
        msx.Ftol = 0.001;
        msx.Itmax = numberIterations;
        #endregion

        foreach (int fold in foldsToRun)
        {
        optimizer.cvFold = fold;
        optimizer.outputRoot = BaseDir(fold);
        string paramRoot = ParamRoot(fold);
        if (CvTag(fold) != "") Console.WriteLine("=== CV {0} ===", CvTag(fold));

        #region loop over pixels
        foreach (var pixel in pixelsRun)
        {
            string pixelID = pixel;

            if (!allPixels.ContainsKey(pixelID)) continue;

            Console.WriteLine("singleTree: pixel {0} start", pixelID);

            // build param limits once (shared across trees of this pixel)
            int paramCalibrated = 0;
            foreach (var name in optimizer.species_nameParam[species].Keys)
                if (optimizer.species_nameParam[species][name].calibration != "") paramCalibrated++;

            // Build Limits matrix once (shared across all trees of this pixel)
            double[,] Limits = new double[paramCalibrated, 2];
            int idx = 0;
            foreach (var name in optimizer.species_nameParam[species].Keys)
            {
                if (optimizer.species_nameParam[species][name].calibration != "")
                {
                    Limits[idx, 1] = optimizer.species_nameParam[species][name].maximum;
                    Limits[idx, 0] = optimizer.species_nameParam[species][name].minimum;
                    idx++;
                }
            }

            optimizer.species = species;
            optimizer.isCalibration = isCalibration;

            #region loop over trees
            foreach (var treeID in allPixels[pixelID].id_YearSeeds.Keys)
            {
                // ── Load existing calibrated file (warm-start non-x params) ──────
                string treeParamFile = Path.Combine(paramRoot, calibrationVariable,
                    $"calibParam_{pixelID.Trim('"')}_{treeID}_{calibrationType}_{modelVersion}.csv");
                var existingCalibrated_tree = LoadCalibratedFile(treeParamFile);
                MergePheno(existingCalibrated_tree, pixelID);

                // Skip only if every x-parameter is already present in the file
                bool allXCalibrated_tree = existingCalibrated_tree.Count > 0 &&
                    optimizer.species_nameParam[species].Keys
                        .Where(n => optimizer.species_nameParam[species][n].calibration != "")
                        .All(n => existingCalibrated_tree.ContainsKey(n));
                if (allXCalibrated_tree)
                {
                    Console.WriteLine("  tree {0} already calibrated — skipping", treeID);
                    continue;
                }

                // Build per-tree param_outCalibration: calibrated file value if present, else default
                var param_outCalibration = new Dictionary<string, float>();
                foreach (var name in optimizer.species_nameParam[species].Keys)
                {
                    if (optimizer.species_nameParam[species][name].calibration == "")
                    {
                        float val = existingCalibrated_tree.ContainsKey(name)
                            ? existingCalibrated_tree[name]
                            : optimizer.species_nameParam[species][name].value;
                        param_outCalibration.Add(name, val);
                    }
                }
                optimizer.param_outCalibration = param_outCalibration;

                Console.WriteLine("  tree {0} start", treeID);

                // build a single-tree pixel for the optimizer
                var singleTreePixel = new pixel();
                singleTreePixel.latitude = allPixels[pixelID].latitude;
                singleTreePixel.longitude = allPixels[pixelID].longitude;
                singleTreePixel.id = allPixels[pixelID].id;
                singleTreePixel.ecoName = allPixels[pixelID].ecoName;
                singleTreePixel.cluster = allPixels[pixelID].cluster;
                foreach (var kv in allPixels[pixelID].dateNDVInorm)
                    singleTreePixel.dateNDVInorm.Add(kv.Key, kv.Value);
                singleTreePixel.id_YearSeeds.Add(treeID, allPixels[pixelID].id_YearSeeds[treeID]);

                optimizer.idPixel = new Dictionary<string, pixel> { { pixelID, singleTreePixel } };

                //assign calibration/validation year split (reproducible random subset)
                optimizer.initializeCalibrationYears();

                // a tree needs at least 3 calibration years (in cross-validation: in this fold);
                // trees observed only after the calibration period (e.g. 2023-2026) are skipped
                if (optimizer.calibrationYears[pixelID][treeID].Count < 3)
                {
                    Console.WriteLine("  tree {0}: fewer than 3 calibration years {1} — skipped", treeID, CvTag(fold));
                    continue;
                }

                // ── Equifinality loop: 1 simplex at a time ───────────────────
                optimizer.currentPixelID = pixelID;
                optimizer.currentTreeID = treeID;
                string logDir_tree = Path.Combine(paramRoot, calibrationVariable);
                optimizer.InitializeEvalLog(logDir_tree);
                msx.NofSimplexes = 1;
                double[,] results = new double[1, 1];
                double bestObj_tree = double.MaxValue;
                for (int iSx = 0; iSx < numberSimplexes; iSx++)
                {
                    optimizer.currentSimplexID = iSx;
                    double[,] sxResult;
                    msx.Seed = SeedFor($"{pixelID.Trim('\"')}|{treeID}|{modelVersion}|{CvTag(fold)}|{calibrationVariable}", iSx);
                    msx.Multistart(optimizer, paramCalibrated, Limits, out sxResult);
                    if (sxResult[0, paramCalibrated] < bestObj_tree)
                    {
                        bestObj_tree = sxResult[0, paramCalibrated];
                        results = sxResult;
                    }
                }
                optimizer.CloseEvalLog();
                // ─────────────────────────────────────────────────────────────

                // collect calibrated parameters
                paramCalibValue = new Dictionary<string, float>();
                int count = 0;
                string header = "param, value";
                List<string> writeParam = new List<string>();
                writeParam.Add(header);
                foreach (var param in optimizer.species_nameParam[species].Keys)
                {
                    if (optimizer.species_nameParam[species][param].calibration != "")
                    {
                        // Write newly calibrated value
                        string lineOut = param + "," + results[0, count].ToString(
                            System.Globalization.CultureInfo.InvariantCulture);
                        writeParam.Add(lineOut);
                        paramCalibValue.Add(param, (float)results[0, count]);
                        count++;
                    }
                    else if (existingCalibrated_tree.ContainsKey(param))
                    {
                        // Preserve previously calibrated value for non-x parameter
                        writeParam.Add(param + "," + existingCalibrated_tree[param].ToString(
                            System.Globalization.CultureInfo.InvariantCulture));
                    }
                }

                // write calibrated parameters to file
                string dir = Path.Combine(paramRoot, calibrationVariable);
                Directory.CreateDirectory(dir);
                File.WriteAllLines(treeParamFile, writeParam);

                // run oneShot with calibrated parameters
                var dateOutputs = new Dictionary<DateTime, output>();
                optimizer.oneShot(paramCalibValue, out dateOutputs);

                Console.WriteLine("  tree {0} calibrated", treeID);
            }
            #endregion

            Console.WriteLine("singleTree: pixel {0} done", pixelID);
        }
        #endregion
        } // end loop over folds

        #endregion
    }
    else
    {
        #region singleTree validation

        #region read reference file with georeferencing
        Dictionary<string, string> pixelCountry_sTree = new Dictionary<string, string>();
        StreamReader sr_sTree = new StreamReader(georef);
        sr_sTree.ReadLine();
        while (!sr_sTree.EndOfStream)
        {
            string[] gline = sr_sTree.ReadLine().Split(',');
            if (gline.Length > 6)
                pixelCountry_sTree[gline[0]] = gline[6];
        }
        sr_sTree.Close();
        #endregion

        Console.WriteLine("singleTree validation loop starts...");

        foreach (int fold in foldsToRun)
        {
        optimizer.cvFold = fold;
        optimizer.outputRoot = BaseDir(fold);
        string paramRoot_v = ParamRoot(fold);

        #region loop over pixels
        foreach (var pixel in pixelsRun)
        {
            string pixelID = pixel;

            if (!allPixels.ContainsKey(pixelID))
            {
                Console.WriteLine("singleTree: pixel {0} not found — skipping", pixelID);
                continue;
            }

            Console.WriteLine("singleTree: pixel {0} start", pixelID);

            optimizer.species = species;
            optimizer.isCalibration = isCalibration;

            if (pixelCountry_sTree.ContainsKey(pixelID))
                optimizer.country = pixelCountry_sTree[pixelID];

            #region loop over trees
            foreach (var treeID in allPixels[pixelID].id_YearSeeds.Keys)
            {
                Console.WriteLine("  tree {0} start", treeID);

                // load calibrated parameters for this tree
                // use config calibrationVariable (e.g. "pheno+seeds"), not the runtime one ("none")
                string treeParamFile_v = Path.Combine(paramRoot_v, config.settings.calibrationVariable,
                    $"calibParam_{pixelID.Trim('"')}_{treeID}_{calibrationType}_{modelVersion}.csv");
                paramCalibValue = LoadCalibratedFile(treeParamFile_v);
                if (paramCalibValue.Count > 0) MergePheno(paramCalibValue, pixelID);

                if (paramCalibValue.Count == 0)
                {
                    Console.WriteLine("  tree {0}: no calibrated parameters found — skipping", treeID);
                    continue;
                }

                // parameters out of calibration: use calibrated file value if present, else default
                var param_outCalibration_stv = new Dictionary<string, float>();
                foreach (var name in optimizer.species_nameParam[species].Keys)
                {
                    if (optimizer.species_nameParam[species][name].calibration == "")
                    {
                        float val = paramCalibValue.ContainsKey(name)
                            ? paramCalibValue[name]
                            : optimizer.species_nameParam[species][name].value;
                        param_outCalibration_stv.Add(name, val);
                    }
                }
                optimizer.param_outCalibration = param_outCalibration_stv;

                // build a single-tree pixel for the optimizer
                var singleTreePixel_v = new pixel();
                singleTreePixel_v.latitude = allPixels[pixelID].latitude;
                singleTreePixel_v.longitude = allPixels[pixelID].longitude;
                singleTreePixel_v.id = allPixels[pixelID].id;
                singleTreePixel_v.ecoName = allPixels[pixelID].ecoName;
                singleTreePixel_v.cluster = allPixels[pixelID].cluster;
                foreach (var kv in allPixels[pixelID].dateNDVInorm)
                    singleTreePixel_v.dateNDVInorm.Add(kv.Key, kv.Value);
                singleTreePixel_v.id_YearSeeds.Add(treeID, allPixels[pixelID].id_YearSeeds[treeID]);

                optimizer.idPixel = new Dictionary<string, pixel> { { pixelID, singleTreePixel_v } };
                if (cvScheme != "none") optimizer.initializeCalibrationYears(); // label calib/valid years in the outputs

                // run model in validation mode (writeOutputsValidation called automatically inside oneShot)
                var dateOutputs_stv = new Dictionary<DateTime, output>();
                optimizer.oneShot(paramCalibValue, out dateOutputs_stv);

                Console.WriteLine("  tree {0} done", treeID);
            }
            #endregion

            Console.WriteLine("singleTree: pixel {0} done", pixelID);
        }
        #endregion
        } // end loop over folds

        #endregion
    }
}
#endregion
#endregion

#region all pixel simulations
#region switch between calibration and validation
else if (calibrationType == "all")
{
    if (isCalibration)
    {
        #region SWELL calibration

        #region define optimizer settings
        //optimizer instance
        MultiStartSimplex msx = new MultiStartSimplex();

        msx.NofSimplexes = numberSimplexes;// 19; //5;
        msx.Ftol = 0.001;
        msx.Itmax = numberIterations;// 999;
        #endregion

        //set calibration variable

        optimizer.calibrationVariable = calibrationVariable;

        #region loop over pixels

        //set pixel to calibrate
        optimizer.idPixel = allPixels;
        SetPhenoOverride(allPixels.Keys);

        //if (pixelID == "Benwell")
        //{

        #region define parameters settings for calibration
        //count parameters under calibration
        int paramCalibrated = 0;
        //loop over parameters
        foreach (var name in optimizer.species_nameParam[species].Keys)
        {
            //add parameter to calibration if calibration field is not empty (x)
            if (optimizer.species_nameParam[species][name].calibration != "") { paramCalibrated++; }

        }
        //set number of dimension in the matrix
        double[,] Limits = new double[paramCalibrated, 2];

        // ── Load existing calibrated file (warm-start non-x params) ─────────────
        string existingFilePath_all = Path.Combine(ParamRoot(0), calibrationVariable,
            $"calibParam_{calibrationType}_{modelVersion}.csv");
        var existingCalibrated_all = LoadCalibratedFile(existingFilePath_all);

        // Parameters out of calibration: use calibrated file value if present, else default
        Dictionary<string, float> param_outCalibration = new Dictionary<string, float>();
        int i = 0;
        foreach (var name in optimizer.species_nameParam[species].Keys)
        {
            if (optimizer.species_nameParam[species][name].calibration != "")
            {
                Limits[i, 1] = optimizer.species_nameParam[species][name].maximum;
                Limits[i, 0] = optimizer.species_nameParam[species][name].minimum;
                i++;
            }
            else
            {
                float val = existingCalibrated_all.ContainsKey(name)
                    ? existingCalibrated_all[name]
                    : optimizer.species_nameParam[species][name].value;
                param_outCalibration.Add(name, val);
            }
        }
        double[,] results = new double[1, 1];
        #endregion

        //set optimizer calibration properties
        optimizer.species = species;
        optimizer.isCalibration = isCalibration;
        optimizer.param_outCalibration = param_outCalibration;

        //assign calibration/validation year split (reproducible random subset)
        optimizer.initializeCalibrationYears();

        // ── Equifinality loop: 1 simplex at a time ───────────────────────────
        optimizer.currentPixelID = "all";
        optimizer.currentTreeID = "";
        string logDir_all = Path.Combine(ParamRoot(0), calibrationVariable);
        optimizer.InitializeEvalLog(logDir_all);
        msx.NofSimplexes = 1;
        double bestObj_all = double.MaxValue;
        for (int iSx = 0; iSx < numberSimplexes; iSx++)
        {
            optimizer.currentSimplexID = iSx;
            double[,] sxResult;
            msx.Seed = SeedFor($"all|{modelVersion}|{calibrationVariable}", iSx);
            msx.Multistart(optimizer, paramCalibrated, Limits, out sxResult);
            if (sxResult[0, paramCalibrated] < bestObj_all)
            {
                bestObj_all = sxResult[0, paramCalibrated];
                results = sxResult;
            }
        }
        optimizer.CloseEvalLog();
        // ─────────────────────────────────────────────────────────────────────

        //get calibrated parameters
        paramCalibValue = new Dictionary<string, float>();
        int count = 0;

        #region write calibrated parameters
        string header = "param, value";
        List<string> writeParam = new List<string>();
        writeParam.Add(header);
        foreach (var param in optimizer.species_nameParam[species].Keys)
        {
            if (optimizer.species_nameParam[species][param].calibration != "")
            {
                // Write newly calibrated value
                string line = param + "," + results[0, count].ToString(
                    System.Globalization.CultureInfo.InvariantCulture);
                writeParam.Add(line);
                paramCalibValue.Add(param, (float)results[0, count]);
                count++;
            }
            else if (existingCalibrated_all.ContainsKey(param))
            {
                // Preserve previously calibrated value for non-x parameter
                writeParam.Add(param + "," + existingCalibrated_all[param].ToString(
                    System.Globalization.CultureInfo.InvariantCulture));
            }
        }

        //write calibrated parameters to file
        string dir = Path.Combine(ParamRoot(0), calibrationVariable);
        Directory.CreateDirectory(dir);
        string filePath = Path.Combine(
            dir,
            $"calibParam_{calibrationType}_{modelVersion}.csv"
        );
        File.WriteAllLines(filePath, writeParam);
        #endregion

        //empty dictionary of dates and outputs objects
        var dateOutputs = new Dictionary<DateTime, output>();
        //execute model with calibrated parameters
        optimizer.oneShot(paramCalibValue, out dateOutputs);

        #endregion

        #endregion
    }
    else
    {
        #region all validation

        // load calibrated parameters (single file for all pixels)
        string calibFilePath_all = Path.Combine(ParamRoot(0), config.settings.calibrationVariable,
            $"calibParam_{calibrationType}_{modelVersion}.csv");
        paramCalibValue = LoadCalibratedFile(calibFilePath_all);

        if (paramCalibValue.Count == 0)
        {
            Console.WriteLine("all: no calibrated parameters found at {0} — aborting", calibFilePath_all);
        }
        else
        {
            // parameters out of calibration: use calibrated file value if present, else default
            Dictionary<string, float> param_outCalibration_all = new Dictionary<string, float>();
            foreach (var name in optimizer.species_nameParam[species].Keys)
            {
                if (optimizer.species_nameParam[species][name].calibration == "")
                {
                    float val = paramCalibValue.ContainsKey(name)
                        ? paramCalibValue[name]
                        : optimizer.species_nameParam[species][name].value;
                    param_outCalibration_all.Add(name, val);
                }
            }

            // set optimizer properties — all pixels at once, same as calibration
            optimizer.species = species;
            optimizer.isCalibration = isCalibration;
            optimizer.param_outCalibration = param_outCalibration_all;
            optimizer.idPixel = allPixels;
            SetPhenoOverride(allPixels.Keys);

            Console.WriteLine("all validation: running oneShot on {0} pixels...", allPixels.Count);

            // run model in validation mode (writeOutputsValidation called automatically inside oneShot)
            var dateOutputs_all = new Dictionary<DateTime, output>();
            optimizer.oneShot(paramCalibValue, out dateOutputs_all);

            Console.WriteLine("all validation: done");
        }

        #endregion
    }
}
else if (calibrationType == "sensitivity")
{
    #region sensitivity analysis

    string sensitivityFile = @"files//parametersData//testMorris.csv";

    sensitivityReader sensitivityReader = new sensitivityReader();
    var sensitivityValues = sensitivityReader.read(sensitivityFile);

    //set calibration variable

    optimizer.calibrationVariable = calibrationVariable;

    #region loop over pixels

    #region define parameters settings for calibration
    //count parameters under calibration
    int paramCalibrated = 0;

    //parameters out of sensitivity
    Dictionary<string, float> param_outSensitivity = new Dictionary<string, float>();
    //populate limits 
    int i = 0;
    foreach (var name in optimizer.species_nameParam[species].Keys)
    {
        if (optimizer.species_nameParam[species][name].sensitivity != "x")
        {
            param_outSensitivity.Add(name, optimizer.species_nameParam[species][name].value);
        }
    }
    #endregion

    //set optimizer calibration properties
    optimizer.species = species;
    optimizer.isCalibration = isCalibration;
    optimizer.param_outCalibration = param_outSensitivity;

    foreach (var parset in sensitivityValues.Keys)
    {
        foreach (var pixel in pixelsRun)
        {
            optimizer.idPixel = new Dictionary<string, pixel> { { pixel, allPixels[pixel] } };
            allPixels[pixel].id_YearSeeds = new Dictionary<string, tree>();
            tree tree = new tree();
            tree.diameter130 = sensitivityValues[parset][22].value;
            allPixels[pixel].id_YearSeeds.Add("testTree", tree);

            //get calibrated parameters
            paramCalibValue = new Dictionary<string, float>();
            foreach (var param in sensitivityValues[parset])
            {
                paramCalibValue.Add(param.classParam + "_" + param.sensitivity, param.value);
            }
            //empty dictionary of dates and outputs objects
            var dateOutputs = new Dictionary<DateTime, output>();

            optimizer.parset = parset;
            //execute model with calibrated parameters
            optimizer.oneShot(paramCalibValue, out dateOutputs);
        }
        Console.WriteLine("Parset {0} run", parset);
    }

    #endregion

    #endregion
}
#endregion
#endregion

#region compute statistics from the multiple validation runs
static float CalculatePercentile(IEnumerable<float> values, int percentile)
{
    // Ensure the values are sorted
    var sortedValues = values.OrderBy(v => v).ToList();

    // Calculate the index of the percentile
    int index = (int)Math.Ceiling((percentile / 100.0) * sortedValues.Count) - 1;

    // Return the value at the calculated index
    return sortedValues[index];
}

// Median function
static float Median(IEnumerable<float> values)
{
    List<float> sortedValues = values.OrderBy(x => x).ToList();
    int count = sortedValues.Count;

    if (count % 2 == 0)
    {
        // Even number of elements, average the middle two
        return (sortedValues[count / 2 - 1] + sortedValues[count / 2]) / 2.0F;
    }
    else
    {
        // Odd number of elements, return the middle one
        return sortedValues[count / 2];
    }
}
#endregion

/// <summary>
/// Reads a calibrated-parameters CSV (header "param, value") and returns a
/// dictionary of paramName → value.  Returns an empty dictionary if the file
/// does not exist or cannot be parsed.
/// </summary>
static Dictionary<string, float> LoadCalibratedFile(string filePath)
{
    var result = new Dictionary<string, float>();
    if (!File.Exists(filePath)) return result;
    try
    {
        using var sr = new StreamReader(filePath);
        sr.ReadLine(); // skip header
        while (!sr.EndOfStream)
        {
            var line = sr.ReadLine();
            if (string.IsNullOrWhiteSpace(line)) continue;
            var parts = line.Split(',');
            if (parts.Length < 2) continue;
            string paramName = parts[0].Trim();
            if (float.TryParse(parts[1].Trim(),
                    System.Globalization.NumberStyles.Float,
                    System.Globalization.CultureInfo.InvariantCulture,
                    out float val))
            {
                result[paramName] = val;
            }
        }
    }
    catch { /* file unreadable — return empty dict */ }
    return result;
}

#region settings from json

public class root
{
    public settings? settings { get; set; }

}

//contains the parameters in the json configuration file
public class settings
{
    public string? calibration { get; set; }
    public string? calibrationVariable { get; set; }
    public string? species { get; set; }
    public string? georeferencingFile { get; set; }
    public string? weatherDirectory { get; set; }
    public string? startPixel { get; set; }
    public string? numberPixels { get; set; }
    public string? numberSimplexes { get; set; }
    public string? numberIterations { get; set; }
    public string? calibrationType { get; set; }
    public string? modelVersion { get; set; }
    public string? numberReplicates { get; set; }
    public string? calibrationFraction { get; set; }

    // cross-validation (optional; absent = original behaviour)
    public string? cvScheme { get; set; }       // "none" | "block" | "period"
    public string? cvNumberFolds { get; set; }  // e.g. "5"
    public string? cvFold { get; set; }         // "1".."cvNumberFolds" or "all"
    public string? cvFirstYear { get; set; }    // e.g. "1980"
    public string? cvLastYear { get; set; }     // e.g. "2022"
    public string? cvCalibStart { get; set; }   // period scheme, e.g. "1980"
    public string? cvCalibEnd { get; set; }     // period scheme, e.g. "2001"

    // calibration protocol v2 (optional; absent = previous behaviour)
    public string? parametersFile { get; set; }    // parameter file with the calibration flags of this step
    public string? runRoot { get; set; }           // root folder of this calibration (e.g. "calib_v2")
    public string? phenologyParamDir { get; set; } // folder with the site-level phenology parameters (step 1)
    public string? objective { get; set; }         // "original" | "v2"
    // calib v3 (optional; absent = previous behaviour)
    public string? carbonFixes { get; set; }       // "true": carbon balance fixes (see optimizer.cs / resources.cs)
    public string? fixedSeed { get; set; }         // "true": reproducible starting points of the simplexes

    public List<string> pixelsRun { get; set; }

}


#endregion

