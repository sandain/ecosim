
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import org.junit.Test;

import ecosim.Binning;
import ecosim.BinLevel;
import ecosim.ParameterEstimate;
import ecosim.ParameterSet;

/**
 *  Tests for ParameterEstimate.
 *
 *  The binning results are built directly, with a sequence length of 1000,
 *  so that a point x sequence differences apart has a sequence criterion
 *  level of 1 - x / 1000. The number of bins at each point is 2^y, so the
 *  points lie exactly on the lines y = 10 - 0.5 x (sigma 0.5) for x <= 8
 *  and y = 7 - 0.125 x (omega 0.125) for x >= 8. The lines cross at y = 6,
 *  so npop is 2^6 = 64.
 */
public class TestParameterEstimate {

    @Test
    public void testTwoLines () {
        ParameterSet result = estimate (LENGTH, twoLines (
            new int[] { 0, 2, 4, 6, 8, 16, 24, 32, 40, 48, 56 }
        ));
        assertEquals ("Omega mismatch.", 0.125d, result.getOmega (), TOLERANCE);
        assertEquals ("Sigma mismatch.", 0.5d, result.getSigma (), TOLERANCE);
        assertEquals ("Npop mismatch.", 64L, (long)result.getNpop ());
    }

    @Test
    public void testFlatTail () {
        // Bins from the cyb.50plus example data. The curve ends with a long
        // run of criterion levels at 3 bins, which must not set the slope of
        // the omega line.
        ParameterSet result = estimate (CYB_LENGTH, criterionBins (new int[] {
            1, 3, 3, 3, 3, 3, 3, 3, 3, 4, 4, 8, 28, 45, 69, 109, 117, 141,
            169, 214, 299, 354, 364, 435, 442, 450, 461, 621, 621, 630, 640,
            768, 781, 896, 1432, 1432, 1433, 1493, 1848, 1848, 1848, 1848
        }));
        assertEquals ("Omega mismatch.", 0.1554d, result.getOmega (), 5.0e-5d);
        assertEquals ("Sigma mismatch.", 0.4570d, result.getSigma (), 5.0e-5d);
        assertEquals ("Npop mismatch.", 118L, (long)result.getNpop ());
    }

    @Test
    public void testSteps () {
        // Bins from a sample of 100 sequences of the cyb.50plus example data.
        // The number of bins falls in steps, and the lines must not be
        // fitted to a split that leaves them nearly parallel.
        ParameterSet result = estimate (CYB_LENGTH, criterionBins (new int[] {
            2, 2, 2, 2, 2, 2, 2, 2, 4, 9, 9, 11, 15, 16, 21, 24, 26, 29, 29,
            33, 35, 41, 42, 45, 45, 45, 54, 54, 54, 54, 60, 60, 60, 60, 89,
            89, 89, 89, 100, 100, 100, 100
        }));
        assertEquals ("Omega mismatch.", 0.1007d, result.getOmega (), 5.0e-5d);
        assertEquals ("Sigma mismatch.", 0.2903d, result.getSigma (), 5.0e-5d);
        assertEquals ("Npop mismatch.", 45L, (long)result.getNpop ());
    }

    @Test
    public void testTooFewPoints () {
        // Two lines need at least four points between the flat ends.
        ParameterSet result = estimate (LENGTH, bins (
            new int[] { 0, 8, 16 }, new int[] { 1024, 64, 32 }
        ));
        assertInvalid (result);
    }

    @Test
    public void testNoValidSplit () {
        // A shallow line at low divergence followed by a steep line: no
        // split has the steeper line at low divergence.
        ParameterSet result = estimate (LENGTH, bins (
            new int[] { 0, 8, 16, 18, 20, 22, 24, 26, 28, 30, 32 },
            new int[] { 1024, 512, 256, 128, 64, 32, 16, 8, 4, 2, 1 }
        ));
        assertInvalid (result);
    }

    /**
     *  Assert that an estimate is not valid: omega and sigma are NaN, and
     *  npop is 1.
     *
     *  @param result The estimate.
     */
    private void assertInvalid (ParameterSet result) {
        assertTrue ("Omega is not NaN.", result.getOmega ().isNaN ());
        assertTrue ("Sigma is not NaN.", result.getSigma ().isNaN ());
        assertEquals ("Npop mismatch.", 1L, (long)result.getNpop ());
    }

    /**
     *  Run the parameter estimate on the binning results, and check that it
     *  ran.
     *
     *  @param length The length of the sequences.
     *  @param binning The binning results.
     *  @return The estimate.
     */
    private ParameterSet estimate (int length, Binning binning) {
        ParameterEstimate estimate = new ParameterEstimate (length, binning);
        estimate.run ();
        assertTrue ("The parameter estimate did not run.", estimate.hasRun ());
        return estimate.getResult ();
    }

    /**
     *  Binning results on the two lines, at the given numbers of sequence
     *  differences.
     *
     *  @param differences The numbers of sequence differences, in order.
     *  @return The binning results.
     */
    private Binning twoLines (int[] differences) {
        int[] levels = new int[differences.length];
        for (int i = 0; i < differences.length; i ++) {
            int x = differences[i];
            double y = x <= 8 ? 10.0d - 0.5d * x : 7.0d - 0.125d * x;
            levels[i] = (int)Math.round (Math.pow (2.0d, y));
        }
        return bins (differences, levels);
    }

    /**
     *  Binning results with the given numbers of bins at the given numbers
     *  of sequence differences. The bin levels are added in increasing
     *  order of sequence criterion level, as Binning produces them.
     *
     *  @param differences The numbers of sequence differences, in order.
     *  @param levels The number of bins at each number of differences.
     *  @return The binning results.
     */
    private Binning bins (int[] differences, int[] levels) {
        Binning binning = new Binning ();
        for (int i = differences.length - 1; i >= 0; i --) {
            Double crit = 1.0d - differences[i] / (double)LENGTH;
            binning.addBinLevel (new BinLevel (crit, levels[i]));
        }
        return binning;
    }

    /**
     *  Binning results with the given numbers of bins at the sequence
     *  criterion levels 0.80 to 0.95 by 0.01, 0.955 to 0.98 by 0.005, and
     *  0.981 to 1.0 by 0.001.
     *
     *  @param levels The number of bins at each level, in increasing order
     *    of sequence criterion level.
     *  @return The binning results.
     */
    private Binning criterionBins (int[] levels) {
        Binning binning = new Binning ();
        for (int i = 0; i < levels.length; i ++) {
            int crit = i < 16 ? 800 + 10 * i :
                i < 22 ? 950 + 5 * (i - 15) : 980 + i - 21;
            binning.addBinLevel (new BinLevel (crit / 1000.0d, levels[i]));
        }
        return binning;
    }

    private static final int LENGTH = 1000;
    private static final int CYB_LENGTH = 282;
    private static final double TOLERANCE = 1.0e-9d;

}
