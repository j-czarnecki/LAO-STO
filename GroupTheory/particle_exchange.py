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

import logging

import sympy as sp

import GroupTheory.operator_properties as operator_properties

try:
  from IPython.display import display
except ImportError:
  display = print


logger = logging.getLogger(__name__)


class ParticleExchangeOperatorClass:
  def __init__(self, particleExchangeOperatorMatrix: sp.Matrix):
    if not operator_properties.isInvolution(particleExchangeOperatorMatrix):
      display(particleExchangeOperatorMatrix)
      raise Exception("Particle exchange operator must be an involution")

    self.particleExchangeOperatorMatrix: sp.Matrix = particleExchangeOperatorMatrix

  def getFermionicEigenvectors(
    self, eigenvectsSolutions: list[tuple[int, int, list[sp.Matrix]]]
  ) -> tuple[int, int, list[sp.Matrix]] | None:
    for eigval, multiplicity, eigvecs in eigenvectsSolutions:
      if eigval == -1:
        return eigval, multiplicity, eigvecs
    logger.warning("No antisymmetric solution found")
    # raise Exception("No antisymmetric solution found")

  def getBosonicEigenvectors(
    self, eigenvectsSolutions: list[tuple[int, int, list[sp.Matrix]]]
  ) -> tuple[int, int, list[sp.Matrix]] | None:
    for eigval, multiplicity, eigvecs in eigenvectsSolutions:
      if eigval == 1:
        return eigval, multiplicity, eigvecs
    logger.warning("No symmetric solution found")
    # raise Exception("No symmetric solution found")
