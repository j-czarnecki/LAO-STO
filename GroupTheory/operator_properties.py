# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
# If you use this code for scientific research, please cite:
# J. Czarnecki et. al.,
# "Superconducting gap symmetry of 2DEG at (111)-oriented LaAlO3/SrTiO3 interface",
# arXiv:2508.05075 (2025).
# https://arxiv.org/abs/2508.05075

import sympy as sp

try:
  from IPython.display import display
except ImportError:
  display = print

import logging

logger = logging.getLogger(__name__)


def orthonormalizeEigvectsSolutions(
  eigenvectsSolutions: list[tuple[int, int, list[sp.Matrix]]],
) -> list[tuple[int, int, list[sp.Matrix]]]:
  # Orthonormalize eigenvectors
  orthonormalSolutions = []
  for eigval, multiplicity, eigvecs in eigenvectsSolutions:
    logger.debug(f"Eigval: {eigval}, multiplicity: {multiplicity}")
    orthonormalEigvecs = sp.GramSchmidt(eigvecs, orthonormal=True)
    orthonormalSolutions.append((eigval, multiplicity, orthonormalEigvecs))
    # display(sp.Matrix.hstack(*orthonormalEigvecs))
  return orthonormalSolutions


def isBasisOrthonormal(eigvecs: list[sp.Matrix]) -> bool:
  # Check orthogonality and normalization
  for i, iVec in enumerate(eigvecs):
    if iVec.norm(2) != 1:
      return False
    for j, jVec in enumerate(eigvecs):
      dotProduct = iVec.dot(jVec)
      if i != j and dotProduct != 0:
        return False
      if i == j and dotProduct != 1:
        return False
  return True


def transformOperatorToNewBasis(operatorMatrix: sp.Matrix, newBasisVectors: list[sp.Matrix]) -> sp.Matrix:
  if len(newBasisVectors[0]) != sp.shape(operatorMatrix)[0]:
    raise Exception("Operator - vector dimension mismatch")

  newBasisOperatorMatrix = sp.zeros(len(newBasisVectors))
  for i, vi in enumerate(newBasisVectors):
    for j, vj in enumerate(newBasisVectors):
      matrixElem = sp.transpose(sp.conjugate(vi)) * (operatorMatrix * vj)
      newBasisOperatorMatrix[i, j] = matrixElem

  return newBasisOperatorMatrix


def isIndempotent(matrix: sp.Matrix) -> bool:
  return sp.Eq(matrix**2, matrix)


def isInvolution(matrix: sp.Matrix) -> bool:
  dim = matrix.shape[0]
  return sp.Eq(matrix**2, sp.eye(dim))
