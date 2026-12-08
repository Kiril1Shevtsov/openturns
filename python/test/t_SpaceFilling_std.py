#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

# Defining parameters
dimension = 5
size = 100

# Build OT LHS algorithm
lhs = ot.LHSExperiment(ot.JointDistribution([ot.Uniform()] * dimension), size)

# Generate design without optimization
design = lhs.generate()

# Defining space fillings
spaceFillingC2 = ot.SpaceFillingC2()
spaceFillingMinDist = ot.SpaceFillingMinDist()
spaceFillingPhiP = ot.SpaceFillingPhiP()
spaceFillingPhiP50 = ot.SpaceFillingPhiP(50)

# print the criteria on this design
print(
    "C2=%f MinDist=%f PhiP=%f, PhiP(50)=%f"
    % tuple(
        [
            sf.evaluate(design)
            for sf in [
                spaceFillingC2,
                spaceFillingMinDist,
                spaceFillingPhiP,
                spaceFillingPhiP50,
            ]
        ]
    )
)

# Finite inputs with an overflowing range must give the same criteria as
# their explicitly normalized unit-cube design.
reference = ot.Sample([[0.0], [0.5], [1.0]])
wide = ot.Sample([[-1.0e308], [0.0], [1.0e308]])
for criterion in (spaceFillingC2, spaceFillingMinDist, spaceFillingPhiP):
    ott.assert_almost_equal(criterion.evaluate(wide), criterion.evaluate(reference))

# An out-of-cube second axis triggers normalization of both axes. Even
# though the first range has no finite reciprocal, its ratios are ordinary.
subnormal = 1.0e-310
tiny_and_shifted = ot.Sample([[0.0, 2.0], [subnormal, 3.0], [2 * subnormal, 4.0]])
reference = ot.Sample([[0.0, 0.0], [0.5, 0.5], [1.0, 1.0]])
for criterion in (spaceFillingC2, spaceFillingMinDist, spaceFillingPhiP):
    ott.assert_almost_equal(
        criterion.evaluate(tiny_and_shifted), criterion.evaluate(reference)
    )
