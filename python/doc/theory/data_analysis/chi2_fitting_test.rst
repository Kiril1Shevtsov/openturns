.. _chi2_fitting_test:

Chi-squared test
----------------

The Pearson :math:`\chi^2` goodness-of-fit test compares a univariate sample
to a candidate continuous or discrete distribution. It compares observed and
expected counts over a partition into :math:`J` bins. Discrete support values
are grouped into bins; for a continuous candidate, its quantiles give bins
of equal probability.

For bin :math:`j`, let :math:`O_j` be the observed count and :math:`p_j` be the
probability of that bin under the candidate distribution. The expected count
is :math:`E_j=\sampleSize p_j` and the test statistic is

.. math::

   D_{\sampleSize} = \sum_{j=1}^{J} \frac{(O_j - E_j)^2}{E_j}.

The bins are constructed so that expected counts are at least the configured
minimum (5 by default). It is the expected count, not the observed count,
that enters this rule.

For a specified distribution and fixed bins, the reference null law is
asymptotically :math:`\chi^2(J-1)`. OpenTURNS subtracts the supplied number
of estimated parameters from the degrees of freedom. With a distribution
fitted on the same data, that adjustment is an approximation: calibration
can depend on how the parameters and bins were fitted.

We apply the test as follows.

We fix a risk :math:`\alpha` (error type I) and we evaluate the associated critical value
:math:`d_\alpha` which is the quantile of order :math:`1-\alpha` of :math:`D_{\sampleSize}`.
Then a decision is made, either by comparing the test statistic to the theoretical threshold
:math:`d_\alpha` (or equivalently by evaluating the p-value of the sample  defined as
:math:`\Prob{D_{\sampleSize} > d_{\sampleSize}}` and by comparing it to :math:`\alpha`):

-  if :math:`d_{\sampleSize}>d_{\alpha}` (or equivalently
   :math:`\Prob{D_{\sampleSize} > d_{\sampleSize}} < \alpha`),
   then we reject :math:`G`,

-  if :math:`d_{\sampleSize} \leq d_{\alpha}` (or equivalently
   :math:`\Prob{D_{\sampleSize} > d_{\sampleSize}} \geq \alpha`),
   then :math:`G` is considered acceptable.


.. topic:: API:

    - See :py:func:`~openturns.FittingTest.ChiSquared`

.. topic:: Examples:

    - See :doc:`/auto_data_analysis/statistical_tests/plot_chi2_fitting_test`

.. topic:: References:

    - [saporta1990]_
    - [dixon1983]_
    - [nisthandbook]_
    - [dagostino1986]_
    - [sprent2001]_
    - [bhattacharyya1997]_
    - [burnham2002]_
