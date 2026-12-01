using runner.data;
using source.data;

namespace runner
{
    //this class reads the NDVI reference data 
    internal class referenceReader
    {
        //this method reads the NDVI data from the .csv file
        internal Dictionary<string, pixel> read(string file)
        {
            //create the dictionary
            Dictionary<string, pixel> idPixel = new Dictionary<string, pixel>();

            //open the stream
            StreamReader sr = new StreamReader(file);
            //read the first line
            sr.ReadLine();

            //loop over lines
            while (!sr.EndOfStream)
            {
                //read the line and split
                string[] line = sr.ReadLine().Split(',', '"');
                //assign the pixel
                string pixel = line[3];

                //if the dictionary does not contain the pixel, add it
                if (!idPixel.ContainsKey(pixel))
                {
                    idPixel.Add(pixel, new pixel());
                    idPixel[pixel].id = line[3];
                    idPixel[pixel].ecoName = line[4];
                    idPixel[pixel].cluster = int.Parse(line[13]);
                    idPixel[pixel].latitude = float.Parse(line[33]);
                }
                int year = int.Parse(line[8]);
                //
                DateTime date = new DateTime(year, 1, 1).AddDays(int.Parse(line[9]));              
            }

            return idPixel;
        }

        public Dictionary<string, pixel> readReferenceData(string file)
        {
            Dictionary<string, pixel> idPixel = new Dictionary<string, pixel>();

            StreamReader sr = new StreamReader(file);
            sr.ReadLine();

            while (!sr.EndOfStream)
            {

                string[] line = sr.ReadLine().Split(',', '"');
                string pixel = line[0];

                if (line.Length == 7)
                {
                    if (!idPixel.ContainsKey(pixel))
                    {

                        idPixel.Add(pixel, new pixel());
                        idPixel[pixel].longitude = float.Parse(line[5]);
                        idPixel[pixel].latitude = float.Parse(line[4]);
                    }
                    int year = int.Parse(line[1]);


                    if (line[6] != "NA")
                    {
                        DateTime date = new DateTime(year, 1, 1).AddDays(int.Parse(line[2]));
                        if (!idPixel[pixel].dateNDVInorm.ContainsKey(date))
                        {
                            //TODO: check for NDVI
                            idPixel[pixel].dateNDVInorm.Add(date, float.Parse(line[6]));
                        }
                    }


                }
            }
            //close the file
            sr.Close();

            return idPixel;
        }

        public Dictionary<string, pixel> readReferenceDataSeeds(string file)
        {
            Dictionary<string, pixel> idPixel = new Dictionary<string, pixel>();

            StreamReader sr = new StreamReader(file);
            sr.ReadLine();

            while (!sr.EndOfStream)
            {
                string[] line = sr.ReadLine().Split(',', '"');
                string pixel = line[0];

                //if (idPixel.Keys.Count < 3)
                //{
                if (!idPixel.ContainsKey(pixel))
                {
                    idPixel.Add(pixel, new pixel());
                    idPixel[pixel].longitude = float.Parse(line[4]);
                    idPixel[pixel].latitude = float.Parse(line[3]);
                }

                if (!idPixel[pixel].id_YearSeeds.ContainsKey(line[2]))
                {
                    idPixel[pixel].id_YearSeeds.Add(line[2], new tree());
                }
                idPixel[pixel].id_YearSeeds[line[2]].id = line[2];
                if (line[6] != "NA")
                {
                    idPixel[pixel].id_YearSeeds[line[2]].diameter130 = float.Parse(line[6]);
                }
                else
                {
                    idPixel[pixel].id_YearSeeds[line[2]].diameter130 = 60F;
                }

                if (line[5] != "NA")
                    idPixel[pixel].id_YearSeeds[line[2]].YearSeeds.Add(int.Parse(line[1]), float.Parse(line[5]));
                //}

            }
            //close the file
            sr.Close();

            return idPixel;
        }

        /// <summary>
        /// Read reference data from BAI file containing seeds, DBH, and ring width.
        /// Header: site, year, treeid, lat, long, seeds, dbh, ringWidth, dbh_recon, bai
        /// col[0]=site  col[1]=year  col[2]=treeid  col[3]=lat  col[4]=long
        /// col[5]=seeds col[6]=dbh   col[7]=ringWidth
        /// - diameter130 is set from the first non-NA dbh encountered per tree.
        /// - ringWidth is year-specific and stored in tree.YearRingWidth[year] (mm/year).
        /// - seeds are stored in tree.YearSeeds[year].
        /// </summary>
        public Dictionary<string, pixel> readReferenceDataSeedsRing(string file, bool isValidation = false)
        {
            Dictionary<string, pixel> idPixel = new Dictionary<string, pixel>();

            StreamReader sr = new StreamReader(file);
            sr.ReadLine(); // skip header

            while (!sr.EndOfStream)
            {
                string[] line = sr.ReadLine().Split(',', '"');
                if (line.Length < 8) continue;
                string pixelName = line[0];

                if (!idPixel.ContainsKey(pixelName))
                {
                    idPixel.Add(pixelName, new pixel());
                    idPixel[pixelName].longitude = float.Parse(line[4],
                        System.Globalization.CultureInfo.InvariantCulture);
                    idPixel[pixelName].latitude = float.Parse(line[3],
                        System.Globalization.CultureInfo.InvariantCulture);
                }

                string treeId = line[2];
                if (!idPixel[pixelName].id_YearSeeds.ContainsKey(treeId))
                {
                    idPixel[pixelName].id_YearSeeds.Add(treeId, new tree());
                }
                idPixel[pixelName].id_YearSeeds[treeId].id = treeId;

                // DBH: use first non-NA value encountered per tree as the initial diameter
                if (line[6] != "NA" && idPixel[pixelName].id_YearSeeds[treeId].diameter130 == 0f)
                {
                    idPixel[pixelName].id_YearSeeds[treeId].diameter130 = float.Parse(line[6],
                        System.Globalization.CultureInfo.InvariantCulture)-0.3f*9f; //training period
                }
                else if (line[6] == "NA" && idPixel[pixelName].id_YearSeeds[treeId].diameter130 == 0f)
                {
                    // default DBH if missing
                    idPixel[pixelName].id_YearSeeds[treeId].diameter130 = 60F;
                }

                // Reference for the DBH term of the objective function: column 9 (dbh_recon, DBH reconstructed
                // from tree rings, cm), stored by year in YearRingWidth and compared with the simulated DBH
                int rwYear = int.Parse(line[1]);
                if (line[7] != "NA" &&
                    !idPixel[pixelName].id_YearSeeds[treeId].YearRingWidth.ContainsKey(rwYear))
                {
                    idPixel[pixelName].id_YearSeeds[treeId].YearRingWidth.Add(rwYear,
                        float.Parse(line[8], System.Globalization.CultureInfo.InvariantCulture));
                }

                // Seeds
                if (line[5] != "NA" &&
                    !idPixel[pixelName].id_YearSeeds[treeId].YearSeeds.ContainsKey(rwYear))
                {
                    if (rwYear < 2023 || isValidation)
                    {
                        idPixel[pixelName].id_YearSeeds[treeId].YearSeeds.Add(rwYear,
                        float.Parse(line[5], System.Globalization.CultureInfo.InvariantCulture));
                    }
                }
            }
            sr.Close();
            return idPixel;
        }
    }
}
