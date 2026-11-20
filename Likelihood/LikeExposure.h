/**
 * @file LikeExposure.h
 * @brief Exposure class for use by the Likelihood tool.
 * @author J. Chiang
 *
 * $Header: /nfs/slac/g/glast/ground/cvs/ScienceTools-scons/Likelihood/Likelihood/LikeExposure.h,v 1.18 2009/06/01 23:34:29 jchiang Exp $
 */

#ifndef Likelihood_LikeExposure_h
#define Likelihood_LikeExposure_h

#include <utility>
#include <vector>

#include "tip/tip_types.h"
#include "map_tools/Exposure.h"

namespace tip {
   class Table;
}

namespace Likelihood {

/**
 * @class LikeExposure
 *
 * @brief Class to aid in computing an exposure time hypercube that
 * includes the ROI time range cuts and GTIs.
 *
 * @author J. Chiang
 *
 */

class LikeExposure : public map_tools::Exposure {

public:

   LikeExposure(double skybin, double costhetabin,
                const std::vector< std::pair<double, double> > & timeCuts,
                const std::vector< std::pair<double, double> > & gtis,
                double zenmax=180., double zenmin=0);

   ~LikeExposure() {
      delete m_weightedExposure;
   }

   LikeExposure(const LikeExposure & other);

   void load(const tip::Table * tuple, bool verbose=true);

   /// @brief Threads load() uses, for both cubes (EXPOSURE and
   /// WEIGHTED_EXPOSURE). See map_tools::Exposure::setNumThreads: the
   /// default is 1, and 0 means the OpenMP default. This hides the base
   /// class version, which would set only EXPOSURE.
   void setNumThreads(int n) {
      map_tools::Exposure::setNumThreads(n);
      m_weightedExposure->setNumThreads(n);
   }

   /// @brief FT2 rows load() bins per pass over the pixels (see
   /// map_tools::Exposure::fill_block). The output doesn't depend on it;
   /// only speed does. The default is s_blockSize. 0 or less restores
   /// the default. For benchmarking; not a tool parameter.
   void setBlockSize(int n) {
      m_blockSize = n > 0 ? static_cast<size_t>(n) : s_blockSize;
   }
   size_t blockSize() const {
      return m_blockSize;
   }

   /// @brief The default block size, chosen by the block-size sweep in
   /// doc/proposals/ltcube-pixel-threading.md.
   static const size_t s_blockSize = 2048;

   /// @brief The WEIGHTED_EXPOSURE cube (this object is EXPOSURE).
   const map_tools::Exposure & weightedExposure() const {
      return *m_weightedExposure;
   }

   tip::Index_t numIntervals() const {
      return m_numIntervals;
   }

   /// @brief Normally one would re-implement the
   /// map_tools::Exposure::write(...) member function from the base
   /// class, but it is not virtual, so we add this method instead to
   /// avoid possible confusion if these classes are used
   /// polymorphically.
   void writeFile(const std::string & outfile) const;

   /// @param start MET start time of interval (seconds)
   /// @param stop MET stop time of interval (seconds)
   /// @param timeCuts Time range cuts
   /// @param gtis Good Time Intervals
   /// @param fraction Fraction of the interval to use in exposure
   ///        calculation.  This is a return value.
   static bool 
   acceptInterval(double start, double stop, 
                  const std::vector< std::pair<double, double> > & timeCuts,
                  const std::vector< std::pair<double, double> > & gtis,
                  double & fraction);

   static double overlap(const std::pair<double, double> & interval1,
                         const std::pair<double, double> & interval2);

protected:

   LikeExposure & operator=(const LikeExposure &) {
      return *this;
   }

private:

   double m_costhetabin;

   /// Copies, not references: the vectors passed to the constructor
   /// may not outlive this object (gtltcube passes locals of
   /// createDataCube, and writes the cube after it returns).
   std::vector< std::pair<double, double> > m_timeCuts;
   std::vector< std::pair<double, double> > m_gtis;

   /// Minimum time to be considered given GTIs (MET s)
   double m_tmin;

   /// Maximum time to be considered given GTIs (MET s)
   double m_tmax;

   /// Number of FT2 intervals that have been loaded.
   tip::Index_t m_numIntervals;

   map_tools::Exposure * m_weightedExposure;

   size_t m_blockSize; ///< see setBlockSize

   static bool overlaps(const std::pair<double, double> & interval1,
                        std::pair<double, double> & interval2);

   void writeFilename(const std::string & outfile) const;

   void writeLivetimes(const std::string & outfile,
                       const map_tools::Exposure * self=0,
                       const std::string & extname="EXPOSURE") const;

   void writeCosbins(const std::string & outfile) const;

   void setCosbinsFieldFormat(const std::string & outfile,
                              const map_tools::Exposure * self,
                              const std::string & extname) const;

   void fitsReportError(int status, const std::string & routine) const;

   void computeCosbins(std::vector<double> & mubounds) const;

};

} // namespace Likelihood

#endif // Likelihood_LikeExposure_h
