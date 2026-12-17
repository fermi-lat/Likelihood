/**
 * @file bench_ltcube.cxx
 * @brief Benchmark driver for the gtltcube livetime-cube calculation.
 *
 * Builds a Likelihood::LikeExposure the same way gtltcube does
 * (src/makeExposureCube/makeExposureCube.cxx, ExposureCube::createDataCube)
 * and times the three phases separately:
 *
 *   read   tip::IFileSvc::readTable() with the gtltcube START/STOP row filter
 *   load   LikeExposure::load()
 *   write  LikeExposure::writeFile()  (only if outfile is given)
 *
 * The cube it writes has the same EXPOSURE, WEIGHTED_EXPOSURE and
 * CTHETABOUNDS contents as gtltcube's, but none of the keywords gtltcube
 * adds afterwards (DSS, DATE, CREATOR) and no GTI extension. Compare it
 * with gtltcube output using compare_ltcubes.py --data-only.
 *
 * Usage (key=value arguments, any order):
 *
 *   bench_ltcube scfile=<FT2 file or @list> tmin=<MET> tmax=<MET>
 *                [sctable=SC_DATA] [binsz=1] [dcostheta=0.025] [phibins=0]
 *                [zmin=0] [zmax=180] [nthreads=1] [blocksize=0]
 *                [outfile=<path>]
 *
 * tmin and tmax are required, as for gtltcube without an event file.
 *
 * Run one configuration per process: healpix::CosineBinner keeps its
 * binning (number of cos-theta and phi bins) in process-wide statics.
 *
 * On success, prints one line of JSON to stdout, prefixed "BENCH_LTCUBE ".
 * Nothing else is written to stdout.
 *
 * This is a development tool. It is built with the package but not
 * installed. See doc/proposals/ltcube-pixel-threading.md.
 */

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "tip/IFileSvc.h"
#include "tip/Table.h"

#include "st_facilities/Util.h"

#include "healpix/CosineBinner.h"

#include "Likelihood/LikeExposure.h"
#include "Likelihood/RoiCuts.h"

namespace {

typedef std::chrono::steady_clock Clock;

double seconds(Clock::time_point t0, Clock::time_point t1) {
   return std::chrono::duration<double>(t1 - t0).count();
}

void usage() {
   std::cerr << "usage: bench_ltcube scfile=<FT2> tmin=<MET> tmax=<MET>\n"
             << "         [sctable=SC_DATA] [binsz=1] [dcostheta=0.025]\n"
             << "         [phibins=0] [zmin=0] [zmax=180] [nthreads=1]\n"
             << "         [blocksize=0 (LikeExposure default)] [outfile=<path>]"
             << std::endl;
}

std::map<std::string, std::string> parseArgs(int argc, char ** argv) {
   std::map<std::string, std::string> args;
   args["sctable"] = "SC_DATA";
   args["binsz"] = "1";
   args["dcostheta"] = "0.025";
   args["phibins"] = "0";
   args["zmin"] = "0";
   args["zmax"] = "180";
   args["nthreads"] = "1";
   args["blocksize"] = "0";
   args["outfile"] = "";
   for (int i = 1; i < argc; i++) {
      std::string arg(argv[i]);
      if (arg == "-h" || arg == "--help") {
         usage();
         std::exit(0);
      }
      size_t eq = arg.find('=');
      if (eq == std::string::npos || eq == 0) {
         throw std::invalid_argument("expected key=value, got '" + arg + "'");
      }
      std::string key(arg.substr(0, eq));
      if (key != "scfile" && key != "tmin" && key != "tmax"
          && args.find(key) == args.end()) {
         throw std::invalid_argument("unknown parameter '" + key + "'");
      }
      args[key] = arg.substr(eq + 1);
   }
   const char * required[] = {"scfile", "tmin", "tmax"};
   for (size_t i = 0; i < 3; i++) {
      if (args.find(required[i]) == args.end()) {
         throw std::invalid_argument(std::string("missing required parameter '")
                                     + required[i] + "'");
      }
   }
   return args;
}

double toDouble(const std::map<std::string, std::string> & args,
                const std::string & key) {
   size_t pos(0);
   const std::string & value(args.at(key));
   double result = std::stod(value, &pos);
   if (pos != value.size()) {
      throw std::invalid_argument("bad number for " + key + ": '" + value + "'");
   }
   return result;
}

/// Same as getTBounds() in makeExposureCube.cxx.
void getTBounds(const std::vector< std::pair<double, double> > & gtis,
                double & tmin, double & tmax) {
   if (gtis.size() > 0) {
      tmin = gtis.at(0).first;
      tmax = gtis.at(0).second;
   }
   for (size_t i(0); i < gtis.size(); i++) {
      if (gtis.at(i).first < tmin) {
         tmin = gtis.at(i).first;
      }
      if (gtis.at(i).second > tmax) {
         tmax = gtis.at(i).second;
      }
   }
}

std::string jsonString(const std::string & value) {
   std::ostringstream out;
   out << '"';
   for (size_t i = 0; i < value.size(); i++) {
      char c = value[i];
      if (c == '"' || c == '\\') {
         out << '\\' << c;
      } else if (static_cast<unsigned char>(c) < 0x20) {
         out << "\\u" << std::hex << std::setw(4) << std::setfill('0')
             << static_cast<int>(c) << std::dec << std::setfill(' ');
      } else {
         out << c;
      }
   }
   out << '"';
   return out.str();
}

} // anonymous namespace

int main(int argc, char ** argv) {
   try {
      Clock::time_point tStart = Clock::now();

      std::map<std::string, std::string> args = parseArgs(argc, argv);
      double tmin = toDouble(args, "tmin");
      double tmax = toDouble(args, "tmax");
      double binsz = toDouble(args, "binsz");
      double dcostheta = toDouble(args, "dcostheta");
      double zmin = toDouble(args, "zmin");
      double zmax = toDouble(args, "zmax");
      long nphibins = std::lround(toDouble(args, "phibins"));
      int nthreads = static_cast<int>(std::lround(toDouble(args, "nthreads")));
      int blocksize = static_cast<int>(std::lround(toDouble(args, "blocksize")));
      const std::string & outfile(args["outfile"]);

// ExposureCube::readRoiCuts() with evfile = "".
      Likelihood::RoiCuts roiCuts;
      roiCuts.setCuts(0, 0, 180, 30, 3e5, tmin, tmax, -1, true);

// ExposureCube::createDataCube() from here on.
      std::vector< std::pair<double, double> > gtis;
      roiCuts.getGtis(gtis);

      double ftmin(0), ftmax(0);
      getTBounds(gtis, ftmin, ftmax);
      static double maxIntervalSize(30);
      ftmin -= 2.*maxIntervalSize;
      ftmax += 2.*maxIntervalSize;
      std::ostringstream filter;
      filter << std::setprecision(20);
      filter << "(START >= " << ftmin << ") && (STOP <= " << ftmax << ")";

      if (nphibins > 0) {
         healpix::CosineBinner::setPhiBins(nphibins);
      }

      std::vector< std::pair<double, double> > timeCuts;
      Likelihood::LikeExposure exposure(binsz, dcostheta, timeCuts, gtis,
                                        zmax, zmin);
      exposure.setNumThreads(nthreads);
      exposure.setBlockSize(blocksize);

      Clock::time_point tSetup = Clock::now();

      std::string scFile = args["scfile"];
      st_facilities::Util::file_ok(scFile);
      std::vector<std::string> scFiles;
      st_facilities::Util::resolve_fits_files(scFile, scFiles);

      double readSeconds(0), loadSeconds(0);
      long nrowsRead(0);
      for (std::vector<std::string>::const_iterator scIt = scFiles.begin();
           scIt != scFiles.end(); ++scIt) {
         st_facilities::Util::file_ok(*scIt);
         Clock::time_point t0 = Clock::now();
         std::unique_ptr<const tip::Table>
            scData(tip::IFileSvc::instance().readTable(*scIt, args["sctable"],
                                                       filter.str()));
         nrowsRead += scData->getNumRecords();
         Clock::time_point t1 = Clock::now();
         exposure.load(scData.get(), false);
         Clock::time_point t2 = Clock::now();
         readSeconds += seconds(t0, t1);
         loadSeconds += seconds(t1, t2);
      }

      double writeSeconds(0);
      if (!outfile.empty()) {
         std::remove(outfile.c_str());
         Clock::time_point t0 = Clock::now();
         exposure.writeFile(outfile);
         writeSeconds = seconds(t0, Clock::now());
      }

      Clock::time_point tEnd = Clock::now();

      const healpix::HealpixArray<healpix::CosineBinner> & data(exposure.data());
      std::ostringstream json;
      json << std::setprecision(17);
      json << "{"
           << "\"scfile\": " << jsonString(scFile) << ", "
           << "\"filter\": " << jsonString(filter.str()) << ", "
           << "\"tmin\": " << tmin << ", "
           << "\"tmax\": " << tmax << ", "
           << "\"binsz\": " << binsz << ", "
           << "\"dcostheta\": " << dcostheta << ", "
           << "\"phibins\": " << nphibins << ", "
           << "\"zmin\": " << zmin << ", "
           << "\"zmax\": " << zmax << ", "
           << "\"nthreads\": " << exposure.numThreads() << ", "
           << "\"blocksize\": " << exposure.blockSize() << ", "
           << "\"nside\": " << data.healpix().nside() << ", "
           << "\"npix\": " << data.size() << ", "
           << "\"bins_per_pixel\": " << data.at(0).size() << ", "
           << "\"nrows_read\": " << nrowsRead << ", "
           << "\"nintervals\": " << exposure.numIntervals() << ", "
           << "\"setup_s\": " << seconds(tStart, tSetup) << ", "
           << "\"read_s\": " << readSeconds << ", "
           << "\"load_s\": " << loadSeconds << ", "
           << "\"write_s\": " << writeSeconds << ", "
           << "\"total_s\": " << seconds(tStart, tEnd) << ", "
           << "\"outfile\": " << jsonString(outfile)
           << "}";
      std::cout << "BENCH_LTCUBE " << json.str() << std::endl;
   } catch (std::invalid_argument & eObj) {
      std::cerr << "bench_ltcube: " << eObj.what() << std::endl;
      usage();
      return 2;
   } catch (std::exception & eObj) {
      std::cerr << "bench_ltcube: " << eObj.what() << std::endl;
      return 1;
   }
   return 0;
}
