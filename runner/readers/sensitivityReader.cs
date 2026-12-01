using System.Collections.Generic;
using runner.data;
using System.IO;

namespace runner
{
    public class sensitivityReader
    {
        public Dictionary<int, List<parameter>> read(string file)
        {
            Dictionary<int, List<parameter>>  set_values = new Dictionary<int, List<parameter>>();

            StreamReader sr = new StreamReader(file);
            sr.ReadLine();

            while(!sr.EndOfStream)
            {
                string[] line = sr.ReadLine().Split(',');

                if(!set_values.ContainsKey(int.Parse(line[1])))
                    set_values.Add(int.Parse(line[1]), new List<parameter>());
                parameter parameter = new parameter();
                parameter.calibration = "x";
                parameter.value = float.Parse(line[3]);
                parameter.minimum = float.Parse(line[3]);
                parameter.maximum = float.Parse(line[3]);
                parameter.classParam = line[2];
                set_values[int.Parse(line[1])].Add(parameter);

            }
            sr.Close();
            return set_values;
        }
    }
}
