using UNIMI.optimizer;
using source.data;
using source.functions;
using runner.data;
using System.Reflection;
using System;

namespace runner
{
    //this class perform the multi-start simplex optimization of SWELL parameters
    internal class optimizer : IOBJfunc
    {
        #region optimizer methods
        int _neval = 0;
        int _ncompute = 0;

        public Dictionary<int, string> _Phenology = new Dictionary<int, string>();
        
        // the number of times that this function is called        
        public int neval
        {
            get
            {
                return _neval;
            }

            set
            {
                _neval = value;
            }
        }

        
        // the number of times where the function is evaluated 
        // (when an evaluation is requested outside the parameters domain this counter is not incremented        
        public int ncompute
        {
            get
            {
                return _ncompute;
            }

            set
            {
                _ncompute = value;
            }
        }
        #endregion

        #region instances of SWELL data types and functions
        //SWELL data types
        output output = new output();
        output outputT1 = new output();
        //instance of the SWELL functions
        VIdynamics NDVIdynamics = new VIdynamics();
        dormancySeason dormancy = new dormancySeason();
        growingSeason growing = new growingSeason();
        source.functions.resources resources = new source.functions.resources();
        source.functions.reproduction reproduction = new source.functions.reproduction();
        source.functions.allometry allometry = new source.functions.allometry();
        #endregion

        #region instance of the weather reader class
        weatherReader weatherReader = new weatherReader();
        #endregion

        #region local variables to perform the optimization
        public Dictionary<string, pixel> idPixel = new Dictionary<string, pixel>();
        public Dictionary<string, Dictionary<string, parameter>> species_nameParam = new Dictionary<string, Dictionary<string, parameter>>();
        public Dictionary<string, float> param_outCalibration = new Dictionary<string, float>();
        public string caseStudy;
        public Dictionary<DateTime, output> date_outputs = new Dictionary<DateTime, output>();
        public string weatherDir;
        public List<string> allWeatherDataFiles;
        public string species;
        public string weatherDataFile;
        public bool isCalibration;
        public string calibrationVariable;
        public string calibrationType;
        //for validation
        public string country;
        public int parset;
        public string modelVersion;

        // calibration/validation year split
        // key: pixelID → treeID → set of calibration years
        public Dictionary<string, Dictionary<string, HashSet<int>>> calibrationYears =
            new Dictionary<string, Dictionary<string, HashSet<int>>>();
        public float calibrationFraction = 0.7f; // overridden from JSON at runtime

        // ── Cross-validation settings (revision, Nov 2026) ───────────────────
        // cvScheme = "none"   : original behaviour (random split by calibrationFraction)
        // cvScheme = "block"  : contiguous blocks of calendar years in [cvFirstYear, cvLastYear];
        //                       block cvFold (1..cvNumberFolds) is left out of the objective function
        // cvScheme = "period" : only years in [cvCalibStart, cvCalibEnd] enter the objective function
        // outputRoot          : prefix for all output folders ("" = original folders)
        public string cvScheme = "none";
        public int cvNumberFolds = 5;
        public int cvFold = 0;
        public int cvFirstYear = 1980;
        public int cvLastYear = 2022;
        public int cvCalibStart = 1980;
        public int cvCalibEnd = 2001;
        public string outputRoot = "";

        // objective function: "original" (previous runs) or "v2" (manuscript, Section 2.2.3)
        public string objective = "original";

        // calib v3 fixes (false = previous behaviour)
        public bool carbonFixes = false;
        // site-level parameters applied per pixel (used by the "all" calibration for the step-1 phenology)
        public Dictionary<string, Dictionary<string, float>> pixelParamOverride = new Dictionary<string, Dictionary<string, float>>();
        float lastCPA_budget = 0;

        // calib v3: Bmax and Bmin from the current allometry; budget per m2 rescaled to conserve total carbon
        void UpdateBudgetCapacity(tree t, parameters p, output o)
        {
            if (lastCPA_budget > 0 && t.crownProjectionArea > 0)
                o.resources.resourceBudget = o.resources.resourceBudget * lastCPA_budget / t.crownProjectionArea;
            o.resources.maximumResourceBudget = p.parResources.resourceBudgetFraction * t.totalBiomass * 1000F * 0.5F / t.crownProjectionArea;
            o.resources.minimumResourceBudgetReproduction = o.resources.maximumResourceBudget * p.parReproduction.reproductionThreshold;
            lastCPA_budget = t.crownProjectionArea;
        }

        void ApplyPixelOverride(parameters p, string id)
        {
            if (!pixelParamOverride.ContainsKey(id)) return;
            var pt = p.GetType();
            foreach (var kv in pixelParamOverride[id])
            {
                string paramClass = kv.Key.Split('_')[0].Trim();
                string propertyName = kv.Key.Split('_')[1].Trim();
                var classProperty = pt.GetField(paramClass);
                if (classProperty == null) continue;
                var classInstance = classProperty.GetValue(p);
                var propertyInfo = classInstance.GetType().GetProperty(propertyName);
                if (propertyInfo == null) continue;
                propertyInfo.SetValue(classInstance, Convert.ChangeType(kv.Value, propertyInfo.PropertyType));
            }
        }

        /// <summary>output folder under outputRoot (created if missing)</summary>
        public string OutDir(string name)
        {
            string d = string.IsNullOrEmpty(outputRoot) ? name : Path.Combine(outputRoot, name);
            Directory.CreateDirectory(d);
            return d;
        }

        /// <summary>block index (0-based) of a calendar year in the blocked cross-validation</summary>
        public int BlockOf(int year)
        {
            int n = cvLastYear - cvFirstYear + 1;
            return (int)Math.Floor((year - cvFirstYear) * (double)cvNumberFolds / n);
        }

        // ── Equifinality logging ──────────────────────────────────────────────
        // Set currentPixelID / currentTreeID / currentSimplexID before each
        // Multistart call.  Call InitializeEvalLog once (per pixel/tree/mode),
        // CloseEvalLog when done.
        public string currentPixelID  = "";
        public string currentTreeID   = "";
        public int    currentSimplexID = 0;

        private List<string>  _calibParamNames = null;
        private StreamWriter  _evalLog         = null;

        /// <summary>
        /// Creates (or appends to) a CSV that logs every valid ObjfuncVal
        /// evaluation: metadata + all calibrated parameter values + objFun.
        /// Call once after species / calibrationType / modelVersion are set.
        /// </summary>
        public void InitializeEvalLog(string logDir)
        {
            _calibParamNames = species_nameParam[species]
                .Where(kv => kv.Value.calibration != "")
                .Select(kv => kv.Key)
                .ToList();

            Directory.CreateDirectory(logDir);
            string safePixel = string.IsNullOrEmpty(currentPixelID) ? "all" : currentPixelID;
            string safeTree  = string.IsNullOrEmpty(currentTreeID)  ? ""
                               : "_" + currentTreeID;
            string logPath = Path.Combine(logDir,
                $"evalLog_{calibrationType}_{modelVersion}_{safePixel}{safeTree}.csv");

            bool writeHeader = !File.Exists(logPath);
            _evalLog = new StreamWriter(logPath, append: true);
            if (writeHeader)
            {
                var cols = new List<string>
                    { "modelVersion", "calibrationType", "pixelID", "treeID",
                      "simplexID", "evalID" };
                cols.AddRange(_calibParamNames);
                cols.Add("objFun");
                _evalLog.WriteLine(string.Join(",", cols));
                _evalLog.Flush();
            }
        }

        /// <summary>Flush and close the evaluation log.</summary>
        public void CloseEvalLog()
        {
            _evalLog?.Flush();
            _evalLog?.Close();
            _evalLog = null;
        }
        // ─────────────────────────────────────────────────────────────────────
        #endregion

        //this method perform the multi-start simplex calibration
        public double ObjfuncVal(double[] Coefficient, double[,] limits)
        {
            #region Calibration methods
            for (int j = 0; j < Coefficient.Length; j++)
            {
                if (Coefficient[j] == 0)
                {
                    break;
                }
                if (Coefficient[j] <= limits[j, 0] | Coefficient[j] > limits[j, 1])
                {
                    return 1E+300;
                }
                
            }
            _neval++;
            _ncompute++;
            #endregion

            #region assign parameters
            // Get the type of the parameters object
            source.data.parameters parameters = new parameters();
            var _parametersType = parameters.GetType();

            int coef = 0;
            foreach (var param in species_nameParam[species_nameParam.Keys.First()].Keys)
            {
                //split class from param name
                string paramClass = param.Split('_')[0].Trim();
                string propertyName = param.Split('_')[1].Trim();

                // Find the class inside the parameters instance
                var classProperty = _parametersType.GetField(paramClass);
                var classInstance = classProperty.GetValue(parameters);

                var propertyInfo = classInstance.GetType().GetProperty(propertyName);

                if (species_nameParam[species_nameParam.Keys.First()][param].calibration != "")
                {
                    object convertedValue = Convert.ChangeType(Coefficient[coef],
                        propertyInfo.PropertyType);
                    propertyInfo.SetValue(classInstance, convertedValue);
                    coef++;
                }
                else
                {
                    propertyInfo.SetValue(classInstance, param_outCalibration[param]);
                }


            }
            #endregion

            //list of errors
            List<double> errors = new List<double>();

            //list of list to store the normalized data
            List<List<float>> referenceSeed = new List<List<float>>();
            List<List<float>> simulatedSeed = new List<List<float>>();

            List<List<float>> referenceRing = new List<List<float>>();
            List<List<float>> simulatedRing = new List<List<float>>();

            List<float> referenceSeedList = new List<float>();
            List<float> simulatedSeedList = new List<float>();

            List<float> referenceRingList = new List<float>();
            List<float> simulatedRingList = new List<float>();
            // DBH pairs of all trees (objective v2)
            List<float> referenceRingAll = new List<float>();
            List<float> simulatedRingAll = new List<float>();

            double objFun = 0;
            //reinitialize Spearman correlation for each tree
            var PearsonCorrelationListSeed = new List<float>();
            var PearsonCorrelationListRing = new List<float>();

            //assign model version
            parameters.modelVersion = modelVersion;
            parameters.carbonFixes = carbonFixes;
            List<float> referenceEvi = new List<float>();
            List<float> simulatedEvi = new List<float>();

            //loop over ids
            foreach (var id in idPixel.Keys)
            {
                ApplyPixelOverride(parameters, id);
                referenceEvi = new List<float>();
                simulatedEvi = new List<float>();
                //reinitialize variables for each site
                output = new output();
                outputT1 = new output();

                // Find the closest point
                string closestFile = 
                    FindClosestPoint(idPixel[id].latitude, 
                    idPixel[id].longitude, allWeatherDataFiles);

                //read weather data
                Dictionary<DateTime, input> weatherData = 
                    weatherReader.readWeather(weatherDir + "//" + closestFile);
                //set cues parameters                
                Year_TempAfterSolstice = new Dictionary<int, float>();
                setCuesParameters(weatherData, idPixel[id].latitude, parameters);
                var deltaTValues = Year_TempAfterSolstice.Keys
                   .Where(year => Year_TempAfterSolstice.ContainsKey(year - 1))
                   .Select(year => Year_TempAfterSolstice[year] - Year_TempAfterSolstice[year - 1])
                   .ToList();
                if (deltaTValues.Count > 0)
                {
                    parameters.parReproduction.temperatureCueMinimum = deltaTValues.Min();
                    parameters.parReproduction.temperatureCueMaximum = deltaTValues.Max();
                }

                if (idPixel[id].id_YearSeeds.Keys.Count == 0)
                {
                    idPixel[id].id_YearSeeds.Add("pheno", new tree());
                }

                // for pheno+seeds: NDVI is pixel-level, so collect it only from the first
                // tree run (NDVI dynamics are independent of allometry)
                bool ndviCollectedForPixel = false;

                foreach (var idTree in idPixel[id].id_YearSeeds.Keys)
                {
                    //reinitialize the lists of seeds
                    referenceSeedList = new List<float>();
                    simulatedSeedList = new List<float>();
                    //reinitialize the lists of rings
                    referenceRingList = new List<float>();
                    simulatedRingList = new List<float>();
                    //reinitialize output objects
                    output = new output();
                    outputT1 = new output();

                    //initialize allometry
                    tree thisTree = idPixel[id].id_YearSeeds[idTree];
                    outputT1.resources.dbhState = thisTree.diameter130;
                    thisTree = allometry.allometryInitialization(thisTree, parameters, output, outputT1);
                    //set initial budget as half of the maximum budget
                    //set initial budget as half of the maximum budget for reproduction
                    outputT1.resources.maximumResourceBudget = parameters.parResources.resourceBudgetFraction * thisTree.totalBiomass * 1000F * 0.5F / thisTree.crownProjectionArea;
                    outputT1.resources.minimumResourceBudgetReproduction = outputT1.resources.maximumResourceBudget * parameters.parReproduction.reproductionThreshold;
                    outputT1.resources.resourceBudget = (outputT1.resources.minimumResourceBudgetReproduction + outputT1.resources.maximumResourceBudget) * .5f;
                    outputT1.resources.dbhState = thisTree.diameter130;
                    lastCPA_budget = thisTree.crownProjectionArea;
                    //loop over dates
                    foreach (var day in weatherData.Keys)
                    {
                        thisTree = allometry.allometryInitialization(thisTree, parameters, output, outputT1);
                        if (carbonFixes && day.Month == 1 && day.Day == 1) UpdateBudgetCapacity(thisTree, parameters, outputT1);
                        //set dbh TODO: CHANGE
                        weatherData[day].tree = thisTree;
                        weatherData[day].vegetationIndex = "NDVI";
                        if (idPixel[id].id_YearSeeds[idTree].YearSeeds.ContainsKey(day.Year))
                        {
                            outputT1.seedReference = idPixel[id].id_YearSeeds[idTree].YearSeeds[day.Year];
                        }

                        //call the model
                        modelCall(weatherData[day], parameters);

                        // --- NDVI collection ---
                        // phenology-only: always; pheno+seeds: only from the first tree per pixel
                        if (calibrationVariable == "phenology" ||
                            (calibrationVariable == "pheno+seeds" && !ndviCollectedForPixel))
                        {
                            if (idPixel[id].dateNDVInorm.ContainsKey(day) && day.Year > 2003)
                            {
                                errors.Add(Math.Pow(idPixel[id].dateNDVInorm[day] - outputT1.vi / 100, 2));
                                referenceEvi.Add(idPixel[id].dateNDVInorm[day]);
                                simulatedEvi.Add(outputT1.vi / 100);
                            }
                        }

                        // --- Seeds collection ---
                        // seeds-only or pheno+seeds: collect seed (and ring) data
                        if (calibrationVariable == "seeds" || calibrationVariable == "pheno+seeds")
                        {
                            if (idPixel[id].id_YearSeeds[idTree].YearSeeds.ContainsKey(day.Year))
                            {
                                // use only calibration years when the split is active;
                                // if calibrationYears is empty (sensitivity mode) all years pass
                                bool isCalibYear =
                                    !calibrationYears.ContainsKey(id) ||
                                    !calibrationYears[id].ContainsKey(idTree) ||
                                     calibrationYears[id][idTree].Contains(day.Year);

                                if (isCalibYear && outputT1.greenDownPercentage == 100 && output.phenoCode == 4)
                                {
                                    var thisReferenceSeed = idPixel[id].id_YearSeeds[idTree].YearSeeds[day.Year];
                                    referenceSeedList.Add(thisReferenceSeed);
                                    simulatedSeedList.Add(output.reproduction.ripeningActualState);

                                    if (idPixel[id].id_YearSeeds[idTree].YearRingWidth.ContainsKey(day.Year))
                                    {
                                        var thisReferenceRing = idPixel[id].id_YearSeeds[idTree].YearRingWidth[day.Year];
                                        referenceRingList.Add(thisReferenceRing);
                                        simulatedRingList.Add(outputT1.resources.dbhState);
                                    }
                                }
                            }
                        }
                    }
                    ndviCollectedForPixel = true; // NDVI already collected from this tree's run
                    //normalize data
                    //reference seed
                    if (referenceSeedList.Count > 0)
                    {
                        float min = referenceSeedList.Min();
                        float max = referenceSeedList.Max();
                        List<float> normalizedReferenceSeed = referenceSeedList.Select(x => (x - min) / (max - min)).ToList();
                        //simulated seed
                        min = simulatedSeedList.Min();
                        max = simulatedSeedList.Max();
                        List<float> normalizedSimulatedSeed = simulatedSeedList.Select(x => (max != min) ? (x - min) / (max - min) : 0).ToList(); ;

                        //populate the list of list
                        referenceSeed.Add(normalizedReferenceSeed);
                        simulatedSeed.Add(normalizedSimulatedSeed);
                        PearsonCorrelationListSeed.Add((float)Math.Round(PearsonCorrelation(normalizedReferenceSeed,
                            normalizedSimulatedSeed),2));

                        if (referenceRingList.Count > 0)
                        {
                            referenceRingAll.AddRange(referenceRingList);
                            simulatedRingAll.AddRange(simulatedRingList);
                            float minRing = referenceRingList.Min();
                            float maxRing = referenceRingList.Max();
                            List<float> normalizedReferenceRing = referenceRingList.Select(x => (maxRing != minRing) ? (x - minRing) / (maxRing - minRing) : 0).ToList();
                            //simulated ring
                            float minRingSim = simulatedRingList.Min();
                            float maxRingSim = simulatedRingList.Max();
                            List<float> normalizedSimulatedRing = simulatedRingList.Select(x => (maxRingSim != minRingSim) ? (x - minRingSim) / (maxRingSim - minRingSim) : 0).ToList(); ;

                            //populate the list of list
                            referenceRing.Add(normalizedReferenceRing);
                            simulatedRing.Add(normalizedSimulatedRing);
                            PearsonCorrelationListRing.Add((float)Math.Round(PearsonCorrelation(normalizedReferenceRing,
                                normalizedSimulatedRing), 2));
                        }

                    }
                }             
            }
            //compute objective function
            float PearsonCorrelSeed = 0;
            float PearsonCorrelEVI = 0;
            float PearsonCorrelRing = 0;
            double rmse = 0;
            double rmseRing = 0;
            double rSquared = 0;
            if (calibrationVariable == "seeds" || calibrationVariable == "pheno+seeds")
            {
                List<float> flattenReference = referenceSeed.SelectMany(list => list).ToList();
                List<float> flattenSimulated = simulatedSeed.SelectMany(list => list).ToList();

                rmse = Math.Round(ComputeRMSE(flattenReference, flattenSimulated),3);

                List<float> flattenReferenceRing = referenceRingList;
                List<float> flattenSimulatedRing = simulatedRingList;
                if (flattenReferenceRing.Count > 0)
                {
                    rmseRing = Math.Round(ComputeRMSE(flattenReferenceRing, flattenSimulatedRing), 3);
                }
                else
                {
                    rmseRing = 0;
                }

                PearsonCorrelSeed = (float)Math.Round(PearsonCorrelationListSeed.Average(),3);
                if (PearsonCorrelationListRing.Count > 0)
                {
                    PearsonCorrelRing = (float)Math.Round(PearsonCorrelationListRing.Average(), 3);
                }
                else
                {
                    PearsonCorrelRing = 1;
                }

                objFun = Math.Round(rmse*0.1 + (1 - PearsonCorrelSeed) *0.4F +
                    (1-PearsonCorrelRing) * 0.5F + rmseRing*0.3, 3);
                if (objective == "v2")
                {
                    // manuscript (Section 2.2.3): RMSE of normalised seeds 0.30, 1 - r seeds 0.50,
                    // 1 - r DBH 0.10, RMSE of DBH relative to the mean observed DBH 0.10
                    rmseRing = 0;
                    if (referenceRingAll.Count > 0)
                        rmseRing = Math.Round(ComputeRMSE(referenceRingAll, simulatedRingAll) / referenceRingAll.Average(), 4);
                    objFun = Math.Round(0.30 * rmse + 0.50 * (1 - PearsonCorrelSeed) +
                        0.10 * (1 - PearsonCorrelRing) + 0.10 * rmseRing, 4);
                    if (double.IsNaN(objFun) || double.IsInfinity(objFun)) objFun = 10;
                    Console.WriteLine("  [v2] relative RMSE DBH = {0} | objective function = {1}", rmseRing, objFun);
                }
                Console.WriteLine("RMSE seed = {0}, r seed = {1} | RMSE ring = {2}, r ring = {3}, Objective function = {4}",
                    rmse, PearsonCorrelSeed, rmseRing, PearsonCorrelRing, objFun);

                // pheno+seeds: combine seed objective with NDVI objective (equal weights)
                if (calibrationVariable == "pheno+seeds" && referenceEvi.Count > 0)
                {
                    double rmseEVI = Math.Round(Math.Sqrt(errors.Sum() / errors.Count), 3);
                    PearsonCorrelEVI = (float)Math.Round(PearsonCorrelation(referenceEvi, simulatedEvi), 4);
                    double objFunPheno = Math.Round(((1 - PearsonCorrelEVI) + rmseEVI) * 0.5, 4);
                    objFun = Math.Round(0.5 * objFun + 0.5 * objFunPheno, 4);
                    Console.WriteLine("  + RMSE EVI = {0}, r EVI = {1} | Combined objective function = {2}",
                        rmseEVI, PearsonCorrelEVI, objFun);
                }
            }
            else
            {
                // phenology only
                rmse = Math.Round(Math.Sqrt(errors.Sum() / errors.Count), 3);
                PearsonCorrelEVI = (float)Math.Round(PearsonCorrelation(referenceEvi, simulatedEvi), 4);
                objFun = Math.Round(((1 - PearsonCorrelEVI) + rmse) * .5F, 4);
                Console.WriteLine("RMSE EVI = {0}, r EVI = {1}, Objective function = {2}",
                    rmse, PearsonCorrelEVI,objFun);
            }
            
           

            // ── Log this evaluation ───────────────────────────────────────────
            if (_evalLog != null && _calibParamNames != null)
            {
                var row = new List<string>
                {
                    modelVersion,
                    calibrationType,
                    currentPixelID,
                    currentTreeID,
                    currentSimplexID.ToString(),
                    _neval.ToString()
                };
                // Cap at _calibParamNames.Count: the Simplex may pass nparam+1
                // elements during initial vertex evaluations (extra 0 slot).
                int nlog = Math.Min(Coefficient.Length, _calibParamNames.Count);
                for (int k = 0; k < nlog; k++)
                    row.Add(Coefficient[k].ToString("G8",
                        System.Globalization.CultureInfo.InvariantCulture));
                row.Add(objFun.ToString("G8",
                    System.Globalization.CultureInfo.InvariantCulture));
                _evalLog.WriteLine(string.Join(",", row));
                _evalLog.Flush();
            }
            // ─────────────────────────────────────────────────────────────────

            //return the objective function
            return objFun;
        }

        Dictionary<int, float> Year_TempAfterSolstice = new Dictionary<int, float>();

        #region objective functions
        static float PearsonCorrelation(List<float> x, List<float> y)
        {
            if (x.Count != y.Count)
                throw new ArgumentException("Lists must have the same length");

            int n = x.Count;

            float meanX = x.Average();
            float meanY = y.Average();

            float sumXY = 0;
            float sumXX = 0;
            float sumYY = 0;

            for (int i = 0; i < n; i++)
            {
                float dx = x[i] - meanX;
                float dy = y[i] - meanY;

                sumXY += dx * dy;
                sumXX += dx * dx;
                sumYY += dy * dy;
            }

            float denominator = (float)Math.Sqrt(sumXX * sumYY);

            if (denominator == 0)
                return float.NaN;

            return sumXY / denominator;
        }
        static double ComputeRMSE(List<float> actual, List<float> predicted)
        {
            if (actual.Count != predicted.Count)
                throw new ArgumentException("Lists must have the same length.");

            double sumSquaredError = 0;

            for (int i = 0; i < actual.Count; i++)
            {
                double error = actual[i] - predicted[i];
                sumSquaredError += error * error;
            }

            double meanSquaredError = sumSquaredError / actual.Count;
            double rmse = Math.Sqrt(meanSquaredError);

            return rmse;
        }
        
     
        #endregion

        #region compute weights for the cues
        static List<float> CalculateWeights(int startDay, int endDay, float latitude)
        {

            //day length solstice
            input inputSolstice = new input();
            inputSolstice.date = new DateTime(inputSolstice.date.Year, 6, 21);
            inputSolstice.latitude = latitude;
            utils.astronomy(inputSolstice);
            float dayLengthSolstice = inputSolstice.radData.dayLength;

            //day length end of july
            input inputEndJuly = new input();
            inputEndJuly.date = new DateTime(inputSolstice.date.Year, 7, 31);
            inputEndJuly.latitude = latitude;
            utils.astronomy(inputEndJuly);
            float dayLengthEndJuly = inputEndJuly.radData.dayLength;

            // Calculate weights for each day
            List<float> weights = new List<float>();
            for (int day = inputSolstice.date.DayOfYear;
                day <= inputEndJuly.date.DayOfYear; day++)
            {
                input input = new input();
                input.date = new DateTime(input.date.Year, 1, 1).AddDays(day);
                input.latitude = latitude;
                utils.astronomy(input);
                float dayLength = input.radData.dayLength;

                // Calculate weight using linear relationship
                float weight = 1 - (dayLengthSolstice - dayLength) / (dayLengthSolstice - dayLengthEndJuly);
                weights.Add(weight);
            }
            return weights;
        }
        static float CalculateWeightedAverage(List<float> values, List<float> weights)
        {
            // Ensure lists have the same length
            if (values.Count != weights.Count)
                throw new ArgumentException("Lists must have the same length.");

            // Compute weighted sum
            float weightedSum = 0;
            for (int i = 0; i < values.Count; i++)
            {
                weightedSum += values[i] * weights[i];
            }

            // Compute weighted average
            float weightedAverage = weightedSum / weights.Sum();
            return weightedAverage;
        }
        #endregion

        /// <summary>
        /// Populates calibrationYears: for each pixel/tree, assigns ~calibrationFraction of the
        /// observed years to calibration and the rest to validation using a deterministic shuffle
        /// (seed = hash of pixelID + "_" + treeID, so the split is reproducible across runs).
        /// Call once after idPixel is set, before Multistart.
        /// NOT called for calibrationType=="sensitivity" (all years used there).
        /// </summary>
        public void initializeCalibrationYears()
        {
            calibrationYears.Clear();
            if (cvScheme == "block")
                Console.WriteLine("[CalibSplit] blocked CV: {0} folds over {1}-{2}, fold {3} left out",
                    cvNumberFolds, cvFirstYear, cvLastYear, cvFold);
            else if (cvScheme == "period")
                Console.WriteLine("[CalibSplit] split period: calibration {0}-{1}", cvCalibStart, cvCalibEnd);
            else
                Console.WriteLine("[CalibSplit] calibrationFraction = {0:P0}", calibrationFraction);

            foreach (var id in idPixel.Keys)
            {
                calibrationYears[id] = new Dictionary<string, HashSet<int>>();
                foreach (var idTree in idPixel[id].id_YearSeeds.Keys)
                {
                    var allYears = idPixel[id].id_YearSeeds[idTree].YearSeeds.Keys
                        .OrderBy(y => y).ToList();

                    if (cvScheme == "block")
                    {
                        // years outside [cvFirstYear, cvLastYear] never enter the objective function
                        calibrationYears[id][idTree] = new HashSet<int>(allYears.Where(y =>
                            y >= cvFirstYear && y <= cvLastYear && BlockOf(y) != cvFold - 1));
                    }
                    else if (cvScheme == "period")
                    {
                        calibrationYears[id][idTree] = new HashSet<int>(allYears.Where(y =>
                            y >= cvCalibStart && y <= cvCalibEnd));
                    }
                    else
                    {
                        // original behaviour: if fewer than 2 years, put everything in calibration
                        int nCalib = allYears.Count < 2
                            ? allYears.Count
                            : Math.Max(1, (int)Math.Round(allYears.Count * calibrationFraction));

                        // deterministic shuffle keyed on pixel+tree string
                        int seed = Math.Abs((id + "_" + idTree).GetHashCode());
                        var rng = new Random(seed);
                        var shuffled = allYears.OrderBy(_ => rng.Next()).ToList();

                        calibrationYears[id][idTree] = new HashSet<int>(shuffled.Take(nCalib));
                    }

                    var calibYears = calibrationYears[id][idTree].OrderBy(y => y).ToList();
                    var validYears = allYears.Except(calibYears).OrderBy(y => y).ToList();

                    Console.WriteLine("[CalibSplit] pixel={0} | tree={1} | total={2} | calib={3} ({4}) | valid={5} ({6})",
                        id, idTree,
                        allYears.Count,
                        calibYears.Count, string.Join(" ", calibYears),
                        validYears.Count, string.Join(" ", validYears));

                    // write the split of this tree (cross-validation runs only)
                    if (cvScheme == "block" || cvScheme == "period")
                    {
                        var lines = new List<string> { "pixel,treeID,year,partition" };
                        foreach (var y in allYears)
                            lines.Add(id + "," + idTree + "," + y + "," + (calibrationYears[id][idTree].Contains(y) ? "calib" : "valid"));
                        File.WriteAllLines(Path.Combine(OutDir("cvYears"),
                            "cvYears_" + modelVersion + "_" + id + "_" + idTree + ".csv"), lines);
                    }
                }
            }
        }

        public void setCuesParameters(Dictionary<DateTime, input> weatherData, float latitude, parameters parameters)
        {
            //loop over years
            foreach (var year in weatherData.Keys.Select(x => x.Year).Distinct())
            {
                var tempAfterSolstice = new List<float>();


                //get the temperature after the solstice
                tempAfterSolstice = weatherData.
                    Where(x => x.Key.Year == year && (x.Key.DayOfYear >= 172 && x.Key.DayOfYear <= 212)).
                    Select(x => (x.Value.airTemperatureMaximum)).ToList();


                if (tempAfterSolstice.Count > 0)
                {
                    Year_TempAfterSolstice.Add(year, tempAfterSolstice.Average());
                }
            }
        }

        //this method is called in the validation run
        public void oneShot(Dictionary<string, float> paramValue, out Dictionary<DateTime, output> date_outputs)
        {
            //reinitialize the date_outputs object
            date_outputs = new Dictionary<DateTime, output>();

            #region assign parameters
            // Get the type of the parameters object
            source.data.parameters parameters = new parameters();
            var _parametersType = parameters.GetType();

            foreach (var param in paramValue.Keys)
            {
                //split class from param name
                string paramClass = param.Split('_')[0].Trim();
                string propertyName = param.Split('_')[1].Trim();

                if (paramClass != "parDimension")
                {
                    // Find the class inside the parameters instance
                    var classProperty = _parametersType.GetField(paramClass);
                    var classInstance = classProperty.GetValue(parameters);

                    var propertyInfo = classInstance.GetType().GetProperty(propertyName);

                    object convertedValue = Convert.ChangeType(paramValue[param],
                        propertyInfo.PropertyType);
                    propertyInfo.SetValue(classInstance, convertedValue);
                }
               
            }

            foreach (var param in param_outCalibration.Keys)
            {
                //split class from param name
                string paramClass = param.Split('_')[0].Trim();
                string propertyName = param.Split('_')[1].Trim();

                // Find the class inside the parameters instance
                var classProperty = _parametersType.GetField(paramClass);
                var classInstance = classProperty.GetValue(parameters);

                var propertyInfo = classInstance.GetType().GetProperty(propertyName);

                object convertedValue = Convert.ChangeType(param_outCalibration[param],
                    propertyInfo.PropertyType);
                propertyInfo.SetValue(classInstance, convertedValue);
            }

            #endregion

            //assign model version
            parameters.modelVersion = modelVersion;
            parameters.carbonFixes = carbonFixes;

            //loop over pixels
            foreach (var id in idPixel.Keys)
            {
                ApplyPixelOverride(parameters, id);
               //reinitialize variables for each site
                output = new output();
                outputT1 = new output();

                // Find the closest point
                string closestFile = FindClosestPoint(idPixel[id].latitude, idPixel[id].longitude, allWeatherDataFiles);

                //read weather
                Dictionary<DateTime, input> weatherData =
                   weatherReader.readWeather(weatherDir + "//" + closestFile);

                //set cues parameters                
                Year_TempAfterSolstice = new Dictionary<int, float>();
                setCuesParameters(weatherData, idPixel[id].latitude, parameters);
                var deltaTValues = Year_TempAfterSolstice.Keys
                    .Where(year => Year_TempAfterSolstice.ContainsKey(year - 1))
                    .Select(year => Year_TempAfterSolstice[year] - Year_TempAfterSolstice[year - 1])
                    .ToList();


                if (deltaTValues.Count > 0)
                {
                    parameters.parReproduction.temperatureCueMinimum = deltaTValues.Min();
                    parameters.parReproduction.temperatureCueMaximum = deltaTValues.Max();
                }

                if (calibrationVariable == "phenology")
                {
                    //reinitialize the date_outputs object
                    date_outputs = new Dictionary<DateTime, output>();

                    //loop over dates
                    foreach (var day in weatherData.Keys)
                    {
                        //assing latitude
                        weatherData[day].latitude = idPixel[id].latitude;
                        weatherData[day].vegetationIndex = "NDVI";
                        //call the SWELL model
                        modelCall(weatherData[day], parameters);

                        //add weather data to output object
                        outputT1.weather.airTemperatureMinimum = weatherData[day].airTemperatureMinimum;
                        outputT1.weather.airTemperatureMaximum = weatherData[day].airTemperatureMaximum;
                        outputT1.weather.precipitation = weatherData[day].precipitation;
                        outputT1.weather.radData.dayLength = weatherData[day].radData.dayLength;
                        outputT1.weather.radData.etr = weatherData[day].radData.etr;

                        //add the NDVI data
                        if (idPixel[id].dateNDVInorm.ContainsKey(day))
                        {
                            outputT1.ndviReference = idPixel[id].dateNDVInorm[day];
                        }

                        //add the object to the output dictionary
                        date_outputs.Add(day, outputT1);
                    }

                    if (isCalibration)
                    {
                        //write the outputs from the calibration run
                        writeOutputsCalibration(id, date_outputs, isCalibration, "pheno");
                    }
                    else
                    {
                        //write the outputs from the validation run
                        writeOutputsValidation(id, date_outputs,"pheno");
                    }
                }
                else if (calibrationVariable == "seeds" || calibrationVariable == "pheno+seeds" ||
                    calibrationVariable=="none")
                {
                    foreach (var idTree in idPixel[id].id_YearSeeds.Keys)
                    {
                        output = new output();
                        outputT1 = new output();

                        //initialize allometry
                        tree thisTree = idPixel[id].id_YearSeeds[idTree];
                         outputT1.resources.dbhState = thisTree.diameter130;
                        thisTree = allometry.allometryInitialization(thisTree, parameters, output, outputT1);
                        //set initial budget as half of the maximum budget for reproduction
                        outputT1.resources.maximumResourceBudget = parameters.parResources.resourceBudgetFraction * thisTree.totalBiomass * 1000F * 0.5F / thisTree.crownProjectionArea;
                        outputT1.resources.minimumResourceBudgetReproduction = outputT1.resources.maximumResourceBudget * parameters.parReproduction.reproductionThreshold;
                        outputT1.resources.resourceBudget = (outputT1.resources.minimumResourceBudgetReproduction + outputT1.resources.maximumResourceBudget) * .5f;

                        date_outputs = new Dictionary<DateTime, output>();
                        outputT1.resources.dbhState = thisTree.diameter130;
                        lastCPA_budget = thisTree.crownProjectionArea;
                        var lastDay = weatherData.Keys.Last();
                        //loop over dates
                        foreach (var day in weatherData.Keys)
                        {
                            //set dbh
                            thisTree = allometry.allometryInitialization(thisTree, parameters, output, outputT1);
                            if (carbonFixes && day.Month == 1 && day.Day == 1) UpdateBudgetCapacity(thisTree, parameters, outputT1);

                            weatherData[day].tree = thisTree;
                            weatherData[day].vegetationIndex = "NDVI";
                            if (idPixel[id].id_YearSeeds[idTree].YearSeeds.ContainsKey(day.Year))
                            {
                                outputT1.seedReference = idPixel[id].id_YearSeeds[idTree].YearSeeds[day.Year];
                            }
                          
                            //call the SWELL model
                            modelCall(weatherData[day], parameters);

                            //add weather data to output object
                            outputT1.weather.airTemperatureMinimum = weatherData[day].airTemperatureMinimum;
                            outputT1.weather.airTemperatureMaximum = weatherData[day].airTemperatureMaximum;
                            outputT1.weather.precipitation = weatherData[day].precipitation;
                            outputT1.weather.radData.dayLength = weatherData[day].radData.dayLength;
                            outputT1.weather.radData.etr= weatherData[day].radData.etr;

                            //add the NDVI data
                            if (idPixel[id].dateNDVInorm.ContainsKey(day))
                            {
                                outputT1.ndviReference = idPixel[id].dateNDVInorm[day];
                            }
                            //add the object to the output dictionary
                            date_outputs.Add(day, outputT1);
                        }

                        if (isCalibration)
                        {
                            if (calibrationType != "sensitivity")
                            {
                                //write the outputs from the calibration run
                                writeOutputsCalibration(id, date_outputs, isCalibration, idTree);
                                writeOutputsCalibrationSynth(id, date_outputs, isCalibration, idTree);
                            }
                            else
                            {
                                //write the outputs from the calibration run
                                //writeOutputsCalibration(id, date_outputs, isCalibration, idTree);
                                writeOutputsSensitivitySynth(id, date_outputs, isCalibration, idTree,Convert.ToString(parset));
                            }
                        }
                        else
                        {
            
                            //write the outputs from the validation run
                            writeOutputsValidation(id, date_outputs, idTree);
                            writeOutputsValidationSynth(id, date_outputs, isCalibration, idTree, parset);
                        }
                    }
                }
            }
        }

        #region write output files from calibration and validation
        //write outputs from the calibration run
        public void writeOutputsCalibration(string id, Dictionary<DateTime, output> date_outputs, bool isCalibration,string idTree)
        {
            if (isCalibration)
            {
                #region write outputs
                //empty list to store outputs
                List<string> toWrite = new List<string>();

                //define the file header
                string header = "pixel,date,treeID,modelVersion,calibrationType," +
                "tmax,tmin,prec,dayLength," +
                 "NDVI_swell,reference,LAI,phenoCode," +
                 "coldStress,heatStress,waterStress," +
                 "resourceRate,resourceState,respirationWood,respirationLeaves," +
                 "resourceBudget,budgetLevel,savedResources,weatherCues," +
                 "floweringInvestment,pollinationEfficiency,reproductionInvestment," +
                 "ripeningActual,referenceSeed,ringWidthRate,ringWidthState,referenceRing,dbhState,dataPartition";
               
                //add the header to the list
                toWrite.Add(header);

                //loop over days
                foreach (var weather in date_outputs.Keys)
                {
                    if (weather.Year >= 1978)
                    {
                        //empty string to store outputs
                        string line = "";

                        //populate this line
                        line += id + ",";
                        line += weather.ToString() + ",";
                        line += idTree + ",";
                        line += modelVersion + ",";
                        line += calibrationType + ",";
                        line += date_outputs[weather].weather.airTemperatureMaximum + ",";
                        line += date_outputs[weather].weather.airTemperatureMinimum + ",";
                        line += date_outputs[weather].weather.precipitation + ",";
                        line += date_outputs[weather].weather.radData.dayLength + ",";
                        line += date_outputs[weather].vi / 100 + ",";
                        if (idPixel[id].dateNDVInorm.ContainsKey(weather))
                        {
                            line += idPixel[id].dateNDVInorm[weather] + ",";
                        }
                        else
                        {
                            line += ",";
                        }
                        line += date_outputs[weather].LAI + ",";
                        line += date_outputs[weather].phenoCode + ",";
                        line += date_outputs[weather].resources.coldStressRate + ",";
                        line += date_outputs[weather].resources.heatStressRate + ",";
                        line += date_outputs[weather].resources.waterStressRate + ",";
                        line += date_outputs[weather].resources.resourcesRate + ",";
                        line += date_outputs[weather].resources.resourcesState + ",";
                        line += date_outputs[weather].resources.respirationWoodRate + ",";
                        line += date_outputs[weather].resources.respirationLeavesRate + ",";
                        line += date_outputs[weather].resources.resourceBudget + ",";
                        line += date_outputs[weather].resources.budgetLevel + ",";
                        line += date_outputs[weather].resources.savedResources + ",";
                        line += date_outputs[weather].reproduction.floweringWeatherCues + ",";
                        line += date_outputs[weather].reproduction.floweringInvestment + ",";
                        line += date_outputs[weather].reproduction.pollinationEfficiency + ",";
                        line += date_outputs[weather].reproduction.reproductionInvestment + ",";
                        line += date_outputs[weather].reproduction.ripeningActualState + ",";
                        if (idPixel[id].id_YearSeeds.ContainsKey(idTree))
                        {
                            if (idPixel[id].id_YearSeeds[idTree].YearSeeds.ContainsKey(weather.Year) &&
                                date_outputs[weather].phenoCode == 4)
                            {
                                line += idPixel[id].id_YearSeeds[idTree].YearSeeds[weather.Year]+",";
                            }
                            else
                            {
                                line += ",";
                            }
                        }
                        else
                        {
                            line += ",";
                        }
                        line += date_outputs[weather].resources.ringWidthRate + ",";
                        line += date_outputs[weather].resources.ringWidthState+",";
                        if (idPixel[id].id_YearSeeds.ContainsKey(idTree))
                        {
                            if (idPixel[id].id_YearSeeds[idTree].YearRingWidth.ContainsKey(weather.Year) &&
                                date_outputs[weather].phenoCode == 4)
                            {
                                line += idPixel[id].id_YearSeeds[idTree].YearRingWidth[weather.Year] + ",";
                            }
                            else
                            {
                                line += ",";
                            }
                        }
                        else
                        {
                            line += ",";
                        }
                        line += date_outputs[weather].resources.dbhState;

                        // dataPartition: "calib" or "valid" only for years with reference seed data
                        string partition = "";
                        if (calibrationYears.ContainsKey(id) && calibrationYears[id].ContainsKey(idTree) &&
                            idPixel[id].id_YearSeeds.ContainsKey(idTree) &&
                            idPixel[id].id_YearSeeds[idTree].YearSeeds.ContainsKey(weather.Year))
                        {
                            partition = calibrationYears[id][idTree].Contains(weather.Year) ? "calib" : "valid";
                        }
                        line += "," + partition;

                        //add the line to the list
                        toWrite.Add(line);
                    }
                }
                //save the file
                System.IO.File.WriteAllLines(Path.Combine(OutDir("outputsCalibration"), "calib_") + calibrationType + "_model_" + modelVersion + "_"  +id + "_" + idTree + ".csv", toWrite);
                #endregion
            }
        }

        public void writeOutputsCalibrationSynth
            (string id, Dictionary<DateTime, output> date_outputs, bool isCalibration, string idTree)
        {
            if (isCalibration)
            {
                #region write outputs
                //empty list to store outputs
                List<string> toWrite = new List<string>();

                //define the file header
                string header = "pixel,date,treeID,modelVersion,calibrationType,simulatedSeed,referenceSeed,dataPartition";

                //add the header to the list
                toWrite.Add(header);
                var writtenYears = new HashSet<int>();
                //loop over days
                foreach (var weather in date_outputs.Keys)
                {
                    if (weather.Year >= 1978)
                    {
                        //empty string to store outputs
                        string line = "";

                        if (idPixel[id].id_YearSeeds[idTree].YearSeeds.ContainsKey(weather.Year) &&
                           date_outputs[weather].phenoCode == 4 &&
                           date_outputs[weather].greenDownPercentage>95)
                        {
                            //populate this line
                            line += id + ",";
                            line += weather.ToString() + ",";
                            line += idTree + ",";
                            line += modelVersion + ",";
                            line += calibrationType + ",";
                            line += date_outputs[weather].reproduction.ripeningActualState + ",";
                            line += idPixel[id].id_YearSeeds[idTree].YearSeeds[weather.Year];

                            // dataPartition column
                            string partition = "";
                            if (calibrationYears.ContainsKey(id) && calibrationYears[id].ContainsKey(idTree))
                            {
                                partition = calibrationYears[id][idTree].Contains(weather.Year) ? "calib" : "valid";
                            }
                            line += "," + partition;

                            //add the line to the list
                            toWrite.Add(line);
                            writtenYears.Add(weather.Year);
                        }
                    }
                }
                //save the file
                System.IO.File.WriteAllLines(Path.Combine(OutDir("outputsCalibrationSynth"), "calib_") + calibrationType + "_model_" + modelVersion +
                    "_" + id + "_" + idTree + ".csv", toWrite);
                #endregion
            }
        }

        public void writeOutputsSensitivitySynth
          (string id, Dictionary<DateTime, output> date_outputs, bool isCalibration, string idTree, string parset)
        {
            if (isCalibration)
            {
                #region write outputs
                //empty list to store outputs
                List<string> toWrite = new List<string>();

                //define the file header
                string header = "pixel,year,doy,treeID,parset,modelVersion,simulatedSeed,simulatedRing";

                //add the header to the list
                toWrite.Add(header);
                var writtenYears = new HashSet<int>();
                //loop over days
                foreach (var weather in date_outputs.Keys)
                {
                    if (weather.Year >= 1978 && !writtenYears.Contains(weather.Year))
                    {
                        string line = "";

                        if (date_outputs[weather].phenoCode == 4 &&
                            date_outputs[weather].greenDownPercentage > 95)
                        {
                            line += id + ",";
                            line += weather.Year + ",";
                            line += weather.DayOfYear + ",";
                            line += idTree + ",";
                            line += parset + ",";
                            line += modelVersion + ",";
                            line += date_outputs[weather].reproduction.ripeningActualState + ",";
                            line += date_outputs[weather].resources.ringWidthState;

                            toWrite.Add(line);
                            writtenYears.Add(weather.Year);
                        }
                    }
                }
                System.IO.File.WriteAllLines(Path.Combine(OutDir("outputsSensitivitySynth"), "model_") + modelVersion +
                    "_" + id + "_parset_" + parset + ".csv", toWrite);
                #endregion
            }
        }

        public void writeOutputsValidationSynth
          (string id, Dictionary<DateTime, output> date_outputs, bool isCalibration, string idTree,
            int parset)
        {

            #region write outputs
            //empty list to store outputs
            List<string> toWrite = new List<string>();

            //define the file header
            string header = "pixel,date,treeID,modelVersion,calibrationType,simulatedSeed,referenceSeed,dataPartition";

            //add the header to the list
            toWrite.Add(header);

            //loop over days
            var writtenYears = new HashSet<int>();
            //loop over days
            foreach (var weather in date_outputs.Keys)
            {
                if (weather.Year >= 1978)
                {
                    //empty string to store outputs
                    string line = "";

                    if (idPixel[id].id_YearSeeds[idTree].YearSeeds.ContainsKey(weather.Year) &&
                       date_outputs[weather].phenoCode == 4 &&
                       date_outputs[weather].greenDownPercentage > 95)
                    {
                        //populate this line
                        line += id + ",";
                        line += weather.ToString() + ",";
                        line += idTree + ",";
                        line += modelVersion + ",";
                        line += calibrationType + ",";
                        line += date_outputs[weather].reproduction.ripeningActualState + ",";
                        line += idPixel[id].id_YearSeeds[idTree].YearSeeds[weather.Year];

                        // dataPartition column
                        string partition = "";
                        if (calibrationYears.ContainsKey(id) && calibrationYears[id].ContainsKey(idTree))
                        {
                            partition = calibrationYears[id][idTree].Contains(weather.Year) ? "calib" : "valid";
                        }
                        line += "," + partition;

                        //add the line to the list
                        toWrite.Add(line);
                        writtenYears.Add(weather.Year);
                    }
                }
            }
            //save the file
            System.IO.File.WriteAllLines(Path.Combine(OutDir("outputsValidationSynth"), "calib_") + calibrationType + "_model_" + modelVersion +
                 "_" + id + "_" + idTree + ".csv", toWrite);
            #endregion

        }


        //write outputs from the validation run
        public void writeOutputsValidation(string id, Dictionary<DateTime, output> date_outputs, string idTree)
        {
            #region write outputs
            //empty list of strings to store outputs
            List<string> toWrite = new List<string>();

            //define file header
            string header = "pixel,date,treeID,modelVersion,calibrationType," +
               "tmax,tmin,prec,dayLength," +
                "NDVI_swell,reference,LAI,phenoCode," +
                "coldStress,heatStress,waterStress," +
                "resourceRate,resourceState,respirationWood,respirationLeaves," +
                "resourceBudget,budgetLevel,savedResources,weatherCues," +
                "floweringInvestment,pollinationEfficiency,reproductionInvestment," +
                "ripeningActual,referenceSeed,ringWidthRate,ringWidthState,referenceRing,dbhState,dataPartition";


            //add the header to the list
            toWrite.Add(header);

            //loop over days
            foreach (var weather in date_outputs.Keys)
            {
                if (weather.Year >= 1978)
                {


                    //empty string to store outputs
                    string line = "";

                    //populate this line
                    line += id + ",";
                    line += weather.ToString() + ",";
                    line += idTree + ",";
                    line += modelVersion + ",";
                    line += calibrationType + ",";
                    line += date_outputs[weather].weather.airTemperatureMaximum + ",";
                    line += date_outputs[weather].weather.airTemperatureMinimum + ",";
                    line += date_outputs[weather].weather.precipitation + ",";
                    line += date_outputs[weather].weather.radData.dayLength + ",";
                    line += date_outputs[weather].vi / 100 + ",";
                    if (idPixel[id].dateNDVInorm.ContainsKey(weather))
                    {
                        line += idPixel[id].dateNDVInorm[weather] + ",";
                    }
                    else
                    {
                        line += ",";
                    }
                    line += date_outputs[weather].LAI + ",";
                    line += date_outputs[weather].phenoCode + ",";
                    line += date_outputs[weather].resources.coldStressRate + ",";
                    line += date_outputs[weather].resources.heatStressRate + ",";
                    line += date_outputs[weather].resources.waterStressRate + ",";
                    line += date_outputs[weather].resources.resourcesRate + ",";
                    line += date_outputs[weather].resources.resourcesState + ",";
                    line += date_outputs[weather].resources.respirationWoodRate + ",";
                    line += date_outputs[weather].resources.respirationLeavesRate + ",";
                    line += date_outputs[weather].resources.resourceBudget + ",";
                    line += date_outputs[weather].resources.budgetLevel + ",";
                    line += date_outputs[weather].resources.savedResources + ",";
                    line += date_outputs[weather].reproduction.floweringWeatherCues + ",";
                    line += date_outputs[weather].reproduction.floweringInvestment + ",";
                    line += date_outputs[weather].reproduction.pollinationEfficiency + ",";
                    line += date_outputs[weather].reproduction.reproductionInvestment + ",";
                    line += date_outputs[weather].reproduction.ripeningActualState + ",";
                    if (idPixel[id].id_YearSeeds.ContainsKey(idTree))
                    {
                        if (idPixel[id].id_YearSeeds[idTree].YearSeeds.ContainsKey(weather.Year) &&
                            date_outputs[weather].phenoCode == 4)
                        {
                            line += idPixel[id].id_YearSeeds[idTree].YearSeeds[weather.Year] + ",";
                        }
                        else
                        {
                            line += ",";
                        }
                    }
                    else
                    {
                        line += ",";
                    }
                    line += date_outputs[weather].resources.ringWidthRate + ",";
                    line += date_outputs[weather].resources.ringWidthState + ",";
                    if (idPixel[id].id_YearSeeds.ContainsKey(idTree))
                    {
                        if (idPixel[id].id_YearSeeds[idTree].YearRingWidth.ContainsKey(weather.Year) &&
                            date_outputs[weather].phenoCode == 4)
                        {
                            line += idPixel[id].id_YearSeeds[idTree].YearRingWidth[weather.Year] + ",";
                        }
                        else
                        {
                            line += ",";
                        }
                    }
                    else
                    {
                        line += ",";
                    }
                    line += date_outputs[weather].resources.dbhState;

                    // dataPartition: "calib" or "valid" only for years with reference seed data
                    string partition = "";
                    if (calibrationYears.ContainsKey(id) && calibrationYears[id].ContainsKey(idTree) &&
                        idPixel[id].id_YearSeeds.ContainsKey(idTree) &&
                        idPixel[id].id_YearSeeds[idTree].YearSeeds.ContainsKey(weather.Year))
                    {
                        partition = calibrationYears[id][idTree].Contains(weather.Year) ? "calib" : "valid";
                    }
                    line += "," + partition;

                    //add the line to the list
                    toWrite.Add(line);

                }

            }

            //save the file
            System.IO.File.WriteAllLines(Path.Combine(OutDir("outputsCalibration"), "valid_") + calibrationType + "_model_" + modelVersion + "_" + id + "_" + idTree + ".csv", toWrite);


            #endregion
        }
        #endregion

        //call the SWELL functions
        public void modelCall(input weatherData, parameters parameters)
        {
            //pass values from the previous day
            output = outputT1;            
            outputT1 = new output();
            outputT1.isDormancyInduced = output.isDormancyInduced;
            outputT1.isInvestmentDecided = output.isInvestmentDecided;
            outputT1.isFloweringCompleted = output.isFloweringCompleted;
            outputT1.isMaximumLAIreached = output.isMaximumLAIreached;
            outputT1.isMinimumLAIreached = output.isMinimumLAIreached;
            outputT1.ndvi_LAImax = output.ndvi_LAImax;
            outputT1.viBudBreak = output.viBudBreak;
            outputT1.resources.PrecipitationMemory = output.resources.PrecipitationMemory;
            outputT1.resources.ET0memory = output.resources.ET0memory;
            outputT1.reproduction.solsticeTemperatureCue = output.reproduction.solsticeTemperatureCue;
            outputT1.resources.maximumResourceBudget = output.resources.maximumResourceBudget;
            outputT1.resources.minimumResourceBudgetReproduction = output.resources.minimumResourceBudgetReproduction;

            if (output.vi == 0)
            {
                output.vi = parameters.parVegetationIndex.minimumVI*100F;
            }
          
            //call the functions
            //dormancy season
            dormancy.induction(weatherData, parameters, output, outputT1);
            dormancy.endodormancy(weatherData, parameters, output, outputT1);
            dormancy.ecodormancy(weatherData, parameters, output, outputT1);
            //growing season
            growing.growthRate(weatherData, parameters, output, outputT1);
            growing.greendownRate(weatherData, parameters, output, outputT1);
            growing.declineRate(weatherData, parameters, output, outputT1);
            //NDVI dynamics
            NDVIdynamics.ndviNormalized(weatherData, parameters, output, outputT1);
            //resources
            resources.photosyntheticRate(weatherData, parameters, output, outputT1);
            reproduction.floweringInvestment(weatherData, parameters, output, outputT1);
            reproduction.pollinationDynamics(weatherData, parameters, output, outputT1);
            reproduction.ripeningDynamics(weatherData, parameters, output, outputT1);
        }

        #region associate the correct grid weather to the corresponding remote sensing pixel
        //find the nearest weather grid with respect to pixel latitude and longitude
        private string FindClosestPoint(double targetLatitude, double targetLongitude, List<string> fileNames)
        {
            double closestDistance = double.MaxValue;
            string closestFileName = null;

            foreach (string fileName in fileNames)
            {
                // Extract latitude and longitude from the file name
                string[] parts = fileName.Replace(".csv", "").Split('_');
                double latitude = double.Parse(parts[0]);
                double longitude = double.Parse(parts[1]);

                // Calculate distance using Haversine formula
                double distance = CalculateDistance(targetLatitude, targetLongitude, latitude, longitude);

                // Update closest point if the current distance is smaller
                if (distance < closestDistance)
                {
                    closestDistance = distance;
                    closestFileName = fileName;
                }
            }

            return closestFileName;
        }

        //calculate distance between pixel and weather grid centroids
        private double CalculateDistance(double lat1, double lon1, double lat2, double lon2)
        {
            // Radius of the Earth in kilometers
            const double R = 6371;
            double dLat = ToRadians(lat2 - lat1);
            double dLon = ToRadians(lon2 - lon1);
            double a = Math.Sin(dLat / 2) * Math.Sin(dLat / 2) +
                       Math.Cos(ToRadians(lat1)) * Math.Cos(ToRadians(lat2)) *
                       Math.Sin(dLon / 2) * Math.Sin(dLon / 2);
            double c = 2 * Math.Atan2(Math.Sqrt(a), Math.Sqrt(1 - a));
            return R * c;
        }

        //conversion to radians
        static double ToRadians(double angle)
        {
            return Math.PI * angle / 180.0;
        }
        #endregion
    }
}
