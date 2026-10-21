import pytest
import sympy as sp
from sympy.physics.quantum import TensorProduct

from GroupTheory.basis_matrices import (
  BasisMatricesFactory,
  NeighborMode,
  OrbitalMode,
  RealSpaceAssembler,
  Representations,
  SpinMode,
  SublatticeMode,
)
from GroupTheory.group_generators import C3vGenerator
from GroupTheory.symbolic_symmetry_projector import SymbolicSymmetryProjectorClass


class TestBasisMatricesFactory:
  def setup_method(self):
    sp.init_printing()
    self.nSublattices = 3  # three sublattices already distinguish all possible modes
    # Define C3 rotation in cartesian coordinate system, where:
    # x || [-1 1 0]
    # y || [-1 -1 2]
    # z || [1 1 1]
    self.c3CartesianCoordinateSystem: sp.Matrix = sp.Matrix([
      [sp.cos(sp.pi * 2 / 3), -sp.sin(sp.pi * 2 / 3), 0],
      [sp.sin(sp.pi * 2 / 3), sp.cos(sp.pi * 2 / 3), 0],
      [0, 0, 1],
    ])
    self.sV1CartesianCoordinateSystem: sp.Matrix = sp.Matrix([
      [-1, 0, 0],
      [0, 1, 0],
      [0, 0, 1],
    ])

  @pytest.mark.parametrize(
    "mode",
    [
      (SpinMode.SINGLET),
      (SpinMode.TRIPLET),
      (SpinMode.BOTH),
      (OrbitalMode.DEFAULT),
      (OrbitalMode.SYMMETRIC),
      (OrbitalMode.INTRA),
      (SublatticeMode.DEFAULT),
      (SublatticeMode.SYMMETRIC_SIMPLIFIED),
      # (SublatticeMode.SYMMETRIC_EXTENDED),
      # (SublatticeMode.SYMMETRIC_FULL),
      (NeighborMode.ONSITE),
      (NeighborMode.NEAREST),
      (NeighborMode.NEXT),
    ],
  )
  def test_getXBasis_basic(
    self,
    mode: SpinMode | OrbitalMode | SublatticeMode | NeighborMode,
  ):
    """
    Check basic geometric properties of representations of symmetry operations.
    """

    representations: Representations = self.__chooseGetBasisCallback(mode)

    dim = sp.shape(representations.c3)[0]

    c3: sp.Matrix = representations.c3
    sV1: sp.Matrix = representations.sV1
    exchange: sp.Matrix = representations.exchange

    assert sp.Eq(c3**3, sp.eye(dim))
    assert sp.Eq(sV1**2, sp.eye(dim))
    assert sp.Eq(sV1 * c3 * sV1, c3.inv())
    assert sp.Eq(c3.T, c3.inv())
    assert sp.Eq(sV1.T, sV1.inv())

    assert sp.Eq(exchange**2, sp.eye(dim))
    assert sp.Eq(c3 * exchange, exchange * c3)
    assert sp.Eq(sV1 * exchange, exchange * sV1)

  @pytest.mark.parametrize(
    "mode, characterC3, characterSV1, c3EigvalsExpected, sV1EigvalsExpected, exchangeEigvalsExpected",
    [
      (SpinMode.SINGLET, sp.S(1), sp.S(1), [sp.S(1)], [sp.S(1)], [sp.S(-1)]),
      (
        SpinMode.TRIPLET,
        sp.S(0),
        sp.S(-1),
        [sp.S(1), sp.exp(sp.I * 2 * sp.pi / 3), sp.exp(sp.I * 4 * sp.pi / 3)],
        [1, -1, -1],
        [1, 1, 1],
      ),
      (
        SpinMode.BOTH,
        sp.S(1),
        sp.S(0),
        [sp.S(1), sp.S(1), sp.exp(sp.I * 2 * sp.pi / 3), sp.exp(sp.I * 4 * sp.pi / 3)],
        [1, 1, -1, -1],
        [-1, 1, 1, 1],
      ),
      (
        OrbitalMode.DEFAULT,
        sp.S(0),
        sp.S(1),
        [
          sp.S(1),
          sp.S(1),
          sp.S(1),
          sp.exp(sp.I * 2 * sp.pi / 3),
          sp.exp(sp.I * 2 * sp.pi / 3),
          sp.exp(sp.I * 2 * sp.pi / 3),
          sp.exp(sp.I * 4 * sp.pi / 3),
          sp.exp(sp.I * 4 * sp.pi / 3),
          sp.exp(sp.I * 4 * sp.pi / 3),
        ],
        [1, 1, 1, 1, 1, -1, -1, -1, -1],
        [1, 1, 1, 1, 1, 1, -1, -1, -1],
      ),
      (
        OrbitalMode.INTRA,
        sp.S(0),
        sp.S(1),
        [sp.S(1), sp.exp(sp.I * 2 * sp.pi / 3), sp.exp(sp.I * 4 * sp.pi / 3)],
        [1, 1, -1],
        [1, 1, 1],
      ),
      (
        SublatticeMode.DEFAULT,
        sp.S(9),  # self.nSublattices ** 2 because of tensor product
        sp.S(9),  # self.nSublattices ** 2 because of tensor product
        [1, 1, 1, 1, 1, 1, 1, 1, 1],
        [1, 1, 1, 1, 1, 1, 1, 1, 1],
        [1, 1, 1, 1, 1, 1, -1, -1, -1],
      ),
      (
        NeighborMode.ONSITE,
        sp.S(1),
        sp.S(1),
        [1],
        [1],
        [1],
      ),
      (
        NeighborMode.NEAREST,
        sp.S(0),
        sp.S(1),
        [sp.S(1), sp.exp(sp.I * 2 * sp.pi / 3), sp.exp(sp.I * 4 * sp.pi / 3)],
        [1, 1, -1],
        [1, 1, 1],
      ),
      (
        NeighborMode.NEXT,
        sp.S(0),
        sp.S(0),
        [
          sp.S(1),
          sp.S(1),
          sp.exp(sp.I * 2 * sp.pi / 3),
          sp.exp(sp.I * 2 * sp.pi / 3),
          sp.exp(sp.I * 4 * sp.pi / 3),
          sp.exp(sp.I * 4 * sp.pi / 3),
        ],
        [1, 1, 1, -1, -1, -1],
        [1, 1, 1, -1, -1, -1],
      ),
    ],
  )
  def test_getXBasis_group_properties(
    self,
    mode: SpinMode | OrbitalMode | SublatticeMode | NeighborMode,
    characterC3: sp.Symbol,
    characterSV1: sp.Symbol,
    c3EigvalsExpected: list,
    sV1EigvalsExpected: list,
    exchangeEigvalsExpected: list,
  ):
    """
    Check traces and spectra of spin representations of symmetry operations.
    """

    representations: Representations = self.__chooseGetBasisCallback(mode)

    c3: sp.Matrix = representations.c3
    sV1: sp.Matrix = representations.sV1
    exchange: sp.Matrix = representations.exchange

    c3Eigvals = c3.eigenvals(multiple=True)
    sV1Eigvals = sV1.eigenvals(multiple=True)
    exchangeEigvals = exchange.eigenvals(multiple=True)

    assert sp.Eq(sp.trace(c3), characterC3)
    assert sp.Eq(sp.trace(sV1), characterSV1)

    self.__checkEigenvalues(c3Eigvals, c3EigvalsExpected)
    self.__checkEigenvalues(sV1Eigvals, sV1EigvalsExpected)
    self.__checkEigenvalues(exchangeEigvals, exchangeEigvalsExpected)

  def test_getBasis_compound_basis(self):
    spinBasis = BasisMatricesFactory.getSpinBasis(SpinMode.BOTH)
    orbBasis = BasisMatricesFactory.getOrbBasis(OrbitalMode.DEFAULT)

    sublatBasis = BasisMatricesFactory.getSublatticeBasis(SublatticeMode.SYMMETRIC_SIMPLIFIED, self.nSublattices)
    onsiteBasis = BasisMatricesFactory.getNeighborsBasis(NeighborMode.ONSITE)
    nearestBasis = BasisMatricesFactory.getNeighborsBasis(NeighborMode.NEAREST)
    nextBasis = BasisMatricesFactory.getNeighborsBasis(NeighborMode.NEXT)

    realSpaceBasis, _, _ = RealSpaceAssembler.getRealSpaceBasis(
      sublatBasis=sublatBasis,
      onsiteBasis=onsiteBasis,
      nearestBasis=nearestBasis,
      nextBasis=nextBasis,
    )

    c3Total = TensorProduct(spinBasis.c3, realSpaceBasis.c3, orbBasis.c3)
    sV1Total = TensorProduct(spinBasis.sV1, realSpaceBasis.sV1, orbBasis.sV1)
    exchangeTotal = TensorProduct(spinBasis.exchange, realSpaceBasis.exchange, orbBasis.exchange)

    dim = sp.shape(c3Total)[0]

    assert sp.Eq(c3Total**3, sp.eye(dim))
    assert sp.Eq(sV1Total**2, sp.eye(dim))
    assert sp.Eq(sV1Total * c3Total * sV1Total, c3Total.inv())
    assert sp.Eq(c3Total.T, c3Total.inv())
    assert sp.Eq(sV1Total.T, sV1Total.inv())

    assert sp.Eq(exchangeTotal**2, sp.eye(dim))
    assert sp.Eq(c3Total * exchangeTotal, exchangeTotal * c3Total)
    assert sp.Eq(sV1Total * exchangeTotal, exchangeTotal * sV1Total)

    c3vGroup = C3vGenerator(c3Total, sV1Total)
    projector = SymbolicSymmetryProjectorClass(
      c3vGroup.irrepsTuple, c3vGroup.conjugacyClassesTuple, c3vGroup.chiTabDict, c3vGroup.representationDim
    )

    projectionMatrices = projector.getProjectionOperators(c3vGroup.getOperationsDict())

    self.__checkProjectorsSum(projectionMatrices)
    self.__checkProjectorsOrthogonality(projectionMatrices)

  def test_getBasis_consistency_nearest(self):
    delta1: sp.Matrix = sp.Matrix([0, -1, 0])
    delta2: sp.Matrix = sp.Matrix([
      sp.sqrt(3) / sp.S(2),
      sp.Rational(1, 2),
      0,
    ])
    delta3: sp.Matrix = sp.Matrix([
      sp.S(-1) * sp.sqrt(3) / sp.S(2),
      sp.Rational(1, 2),
      0,
    ])

    deltas = [delta1, delta2, delta3]
    nearestBasis = BasisMatricesFactory.getNeighborsBasis(NeighborMode.NEAREST)

    self.__checkPermutationMatrixAction(self.c3CartesianCoordinateSystem, nearestBasis.c3, deltas)
    self.__checkPermutationMatrixAction(self.sV1CartesianCoordinateSystem, nearestBasis.sV1, deltas)

  def test_getBasis_consistency_next(self):
    delta1: sp.Matrix = sp.Matrix([sp.sqrt(3), 0, 0])
    delta2: sp.Matrix = sp.Matrix([
      sp.sqrt(3) / sp.S(2),
      sp.Rational(3, 2),
      0,
    ])
    delta3: sp.Matrix = sp.Matrix([
      sp.S(-1) * sp.sqrt(3) / sp.S(2),
      sp.Rational(3, 2),
      0,
    ])

    deltas = [delta1, delta2, delta3, -delta1, -delta2, -delta3]
    nextBasis = BasisMatricesFactory.getNeighborsBasis(NeighborMode.NEXT)

    self.__checkPermutationMatrixAction(self.c3CartesianCoordinateSystem, nextBasis.c3, deltas)
    self.__checkPermutationMatrixAction(self.sV1CartesianCoordinateSystem, nextBasis.sV1, deltas)

  def test_getBasis_consistency_orbital(self):
    alpha1: sp.Matrix = sp.Matrix([0, 1, 0])
    alpha2: sp.Matrix = sp.Matrix([
      sp.sqrt(3) / sp.S(2),
      -sp.Rational(1, 2),
      0,
    ])
    alpha3: sp.Matrix = sp.Matrix([
      sp.S(-1) * sp.sqrt(3) / sp.S(2),
      -sp.Rational(1, 2),
      0,
    ])

    x, y, z = sp.symbols("x y z", real=True)
    variables: sp.Matrix = sp.Matrix([x, y, z])

    alphas = [alpha1, alpha2, alpha3]
    orbitals = self.__getOrbitalsShapes(alphas, variables)

    alphasRotated = []
    for alpha in alphas:
      # TODO: Clarify that the following logic is correct:
      # I define alphas as my new coordinate system's basis vectors.
      # Thus, I can easily relate each orbital with a product of two alphas.
      # Therefore, if I want to know how to rotate the orbitals by 120 degrees counterclowise,
      # I have to transform the basis in opposite direction i.e. clockwise.
      # This corresponds to a transposition of R(2 * pi / 3) around Z axis.
      alphasRotated.append(self.c3CartesianCoordinateSystem.T * alpha)

    orbitalsRotated = self.__getOrbitalsShapes(alphasRotated, variables)

    orbBasis = BasisMatricesFactory.getOrbBasis(OrbitalMode.INTRA)

    # Check C3 action
    for i, orbital in enumerate(orbitals):
      targetIndex = None
      for j in range(len(orbitals)):
        if sp.Eq(orbBasis.c3[i, j], sp.S(1)):
          targetIndex = j
      assert sp.Eq(sp.expand(orbital), sp.expand(orbitalsRotated[targetIndex]))

    alphasMirrored = []
    for alpha in alphas:
      alphasMirrored.append(self.sV1CartesianCoordinateSystem * alpha)
    orbitalsMirrored = self.__getOrbitalsShapes(alphasMirrored, variables)

    # Check $\sigma_{v1}$ action
    for i, orbital in enumerate(orbitals):
      targetIndex = None
      for j in range(len(orbitals)):
        if sp.Eq(orbBasis.sV1[i, j], sp.S(1)):
          targetIndex = j
      assert sp.Eq(sp.expand(orbital), sp.expand(orbitalsMirrored[targetIndex]))

  def test_getBasis_consistency_spin(self):
    s0: sp.Matrix = sp.eye(2)
    sx: sp.Matrix = sp.Matrix([[0, 1], [1, 0]])
    sy: sp.Matrix = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz: sp.Matrix = sp.Matrix([[1, 0], [0, -1]])
    basisMatrices = [-sp.I * s0 * sy, -sp.I * sx * sy, -sp.I * sy * sy, -sp.I * sz * sy]
    d0, dx, dy, dz = sp.symbols("d_0 d_x d_y d_z")
    dCoeffs = sp.Matrix([d0, dx, dy, dz])
    dCoeffsRotated = sp.zeros(4, 1)

    print("")

    # TODO: Clarify the following logic:
    # since again, I transform the basis matrices of d vector,
    # I have to implement clockwise rotation of basis to know the effect of
    # counterclowise rotation of d-vector.
    c3Angle = -sp.pi * 2 / 3
    # $cos(\alpha/2) * \sigma_0 + i sin(\alpha/2) * \sigma_z$
    c3RotationSu2 = sp.cos(c3Angle / 2) * s0 + sp.I * sp.sin(c3Angle / 2) * sz
    for nMatrix, basisMatrix in enumerate(basisMatrices):
      print("Basis matrix")
      sp.pprint(basisMatrix)
      su2Rotated = sp.simplify(c3RotationSu2 * basisMatrix * c3RotationSu2.T)
      sp.pprint(su2Rotated)
      dRotated = sp.S(0)
      for i, dBasisMatrix in enumerate(basisMatrices):
        # TODO: Why 1/2 has to appear here? I lack normalization, but where?
        projection = (dBasisMatrix.H * su2Rotated).trace() * sp.Rational(1, 2)
        dRotated += projection * dCoeffs[i]
      dCoeffsRotated[nMatrix] = sp.simplify(dRotated)

    print("SU(2)-derived rotation")
    sp.pprint(dCoeffsRotated)

    # Now implement the rotation of d-vector from BasisMatricesFactory:
    spinBasis = BasisMatricesFactory.getSpinBasis(SpinMode.BOTH)
    dCoeffsRotatedFactory = spinBasis.c3 * dCoeffs
    print("SO(3) rotation of d-vector")
    sp.pprint(dCoeffsRotatedFactory)

    assert sp.Eq(dCoeffsRotated, dCoeffsRotatedFactory)

  """
  ============================================================================
  ============================== HELPER METHODS ==============================
  ============================================================================
  """

  def __checkEigenvalues(self, eigenvaluesComputed: list[sp.Symbol], eigenvaluesExpected: list[sp.Symbol]):
    assert len(eigenvaluesExpected) == len(eigenvaluesComputed)

    for eigvalComputed in eigenvaluesComputed:
      found = False
      for i, eigvalExpected in enumerate(eigenvaluesExpected):
        if sp.Eq(eigvalComputed, sp.re(eigvalExpected) + sp.I * sp.im(eigvalExpected)):
          found = True
          eigenvaluesExpected.pop(i)
          break
      if not found:
        pytest.fail(f"No matching eigenvalue for {eigvalComputed} in {eigenvaluesExpected}.")

  def __chooseGetBasisCallback(
    self,
    mode: SpinMode | OrbitalMode | SublatticeMode | NeighborMode,
  ) -> Representations:
    representations: Representations | None = None
    if type(mode) == SpinMode:
      representations = BasisMatricesFactory.getSpinBasis(mode)
    elif type(mode) == OrbitalMode:
      representations = BasisMatricesFactory.getOrbBasis(mode)
    elif type(mode) == SublatticeMode:
      representations = BasisMatricesFactory.getSublatticeBasis(mode, self.nSublattices)
    elif type(mode) == NeighborMode:
      representations = BasisMatricesFactory.getNeighborsBasis(mode)
    else:
      pytest.fail(f"Unknown mode: {mode}.")

    return representations

  def __checkProjectorsOrthogonality(self, projectionMatrices: dict[str, sp.Matrix]):
    for keyOne, projectorOne in projectionMatrices.items():
      dimOne = sp.shape(projectorOne)[0]

      for keyTwo, projectorTwo in projectionMatrices.items():
        dimTwo = sp.shape(projectorTwo)[0]

        assert dimOne == dimTwo

        if keyOne == keyTwo:
          # Check indepotence
          assert sp.Eq(sp.simplify(projectorOne * projectorTwo), projectorOne)
        else:
          assert sp.Eq(sp.simplify(projectorOne * projectorTwo), sp.zeros(dimOne))

  def __checkProjectorsSum(self, projectionMatrices: dict[str, sp.Matrix]):
    dim = sp.shape(projectionMatrices[list(projectionMatrices.keys())[0]])[0]
    sumMatrix = sp.Matrix.zeros(dim)

    for _, projector in projectionMatrices.items():
      sumMatrix += projector

    assert sp.Eq(sumMatrix, sp.eye(dim))

  def __checkPermutationMatrixAction(
    self, cartesianOperator: sp.Matrix, permutationMatrix: sp.Matrix, basis: list[sp.Matrix]
  ):
    for i, delta in enumerate(basis):
      deltaRotated = cartesianOperator * delta

      targetIndex = None
      for j in range(len(basis)):
        if sp.Eq(permutationMatrix[i, j], sp.S(1)):
          targetIndex = j
      assert sp.Eq(deltaRotated, basis[targetIndex])

  def __getOrbitalsShapes(self, alphas: list[sp.Matrix], variables: sp.Matrix) -> list:
    orbitals = [None, None, None]
    orbitals[0] = variables.dot(alphas[0]) * variables.dot(alphas[1])  # YZ
    orbitals[1] = variables.dot(alphas[0]) * variables.dot(alphas[2])  # ZX
    orbitals[2] = variables.dot(alphas[1]) * variables.dot(alphas[2])  # XY
    return orbitals
