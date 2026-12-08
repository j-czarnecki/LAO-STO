!! This file is part of LAO-STO.
!!
!! Copyright (C) 2025 Julian Czarnecki
!!
!! This program is free software: you can redistribute it and/or modify
!! it under the terms of the GNU General Public License as published by
!! the Free Software Foundation, either version 3 of the License, or
!! (at your option) any later version.
!!
!! This program is distributed in the hope that it will be useful,
!! but WITHOUT ANY WARRANTY; without even the implied warranty of
!! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!! GNU General Public License for more details.
!!
!! You should have received a copy of the GNU General Public License
!! along with this program.  If not, see <https://www.gnu.org/licenses/>.
!!
!! If you use this code for scientific research, please cite:
!! J. Czarnecki et. al.,
!! "Superconducting gap symmetry of 2DEG at (111)-oriented LaAlO3/SrTiO3 interface",
!! arXiv:2508.05075 (2025).
!! https://arxiv.org/abs/2508.05075

#include "macros_def.f90"

MODULE self_consistency
use, intrinsic :: iso_fortran_env, only: real64, int8, int16, int32, int64
USE parameters
USE reader
USE logger
USE types
USE writers
USE neighbours
IMPLICIT NONE
CONTAINS

SUBROUTINE SET_GAMMA_INITIAL(Gamma_SC, J_tensor_crs, gamma_start_nearest, gamma_start_next, discretization)
  !! This subroutine sets initial values of superconducting couplings
  !! based on the energy tensors i.e. sets values relevant to the non-zero elements of tensors
  !! to gamma_start_nearest(next) and others to zero.
  !! TODO: This should eventually enable all possible pairing and randomize the initial condition.
  !! This way, it could be run several times to find the lowest-energy solution.
  IMPLICIT NONE
  TYPE(discretization_t), INTENT(IN) :: discretization !! Discretization parameters used in calculations
  TYPE(crs_matrix_t), INTENT(IN) :: J_tensor_crs !! Interaction tensor for superconducting coupling
  !TODO: Currently lets assume that onsite pairing is zero and is not implemented.
  ! Nevertheless, it should be added in the future as gamma_start_onsite.
  REAL(REAL64), INTENT(IN) :: gamma_start_nearest, gamma_start_next !! Starting value of superconducting coupling for nearest neighbours and next neighbours
#if BASIS_MODE == SPIN_ORBITAL_BASIS
  COMPLEX(REAL64), INTENT(OUT) :: Gamma_SC(0:(N_ALL_NEIGHBOURS_UNIT_CELL), &
                                         & discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % SUBBANDS)
#elif BASIS_MODE == HELICAL_BASIS || BASIS_MODE == TRANSFORM_BASIS
  COMPLEX(REAL64), INTENT(OUT) :: Gamma_SC(discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % SUBBANDS)
#endif
  INTEGER(INT32) :: spin1, spin2, spin3, spin4, spin_opposite
  LOGICAL :: set_to_nonzero_nearest_opposite_spin, set_to_nonzero_next_opposite_spin
  LOGICAL :: set_to_nonzero_nearest_same_spin, set_to_nonzero_next_same_spin
  REAL(REAL64), PARAMETER :: eps = 1e-9 !! To compare reals
  REAL(REAL64), PARAMETER :: spin_offset_fraction = 0.05
  REAL(REAL64) :: spin_sign
  INTEGER(INT32) :: i
  INTEGER(INT32) :: Dematricized_indices(2)
  INTEGER(INT32) :: last_crs_row_index
  INTEGER(INT32) :: Degrees_of_freedom_row(4)
  Gamma_SC = CMPLX(0.0, 0.0, KIND=REAL64)

  DO i = 1, discretization % derived % DIM_POSITIVE_K**2
    !! If he row pointer are the same, it means that i-th row consists of zeros only
    IF (J_tensor_crs % Row_indices(i + 1) .NE. J_tensor_crs % Row_indices(i)) THEN
      Dematricized_indices = get_dematricized_indeces(i, discretization % derived % DIM_POSITIVE_K)
#if BASIS_MODE == SPIN_ORBITAL_BASIS
      Degrees_of_freedom_row = get_degress_of_freedom_from_index(Dematricized_indices(1), discretization)
      spin_sign = (-1)**(Degrees_of_freedom_row(3))
      Gamma_SC(1:N_NEAREST_NEIGHBOURS, Dematricized_indices(1), Dematricized_indices(2), :) = gamma_start_nearest * spin_sign
      Gamma_SC(N_NEAREST_NEIGHBOURS + 1:N_ALL_NEIGHBOURS_UNIT_CELL, Dematricized_indices(1), Dematricized_indices(2), :) = gamma_start_next * spin_sign
#elif BASIS_MODE == HELICAL_BASIS || BASIS_MODE == TRANSFORM_BASIS
      ! TODO: The sign should be controlled at input
      Gamma_SC(Dematricized_indices(1), Dematricized_indices(2), :) = gamma_start_nearest !* (-1.0)**(Dematricized_indices(1))
#endif
    END IF
  END DO

  !Printing initial values
  CALL PRINT_GAMMA(Gamma_SC, "Gamma_SC_initial", discretization)

END SUBROUTINE SET_GAMMA_INITIAL

SUBROUTINE CHECK_CONVERGENCE(sc_flag, Gamma_old, Gamma_new, Charge_dens, Charge_dens_new, gamma_max_error_prev, gamma_max_error, charge_max_error_prev, charge_max_error, sc_iter, self_consistency, discretization)
  IMPLICIT NONE

  TYPE(discretization_t), INTENT(IN) :: discretization
  TYPE(self_consistency_t), INTENT(INOUT) :: self_consistency
  LOGICAL, INTENT(INOUT) :: sc_flag
#if BASIS_MODE == SPIN_ORBITAL_BASIS
  COMPLEX(REAL64), INTENT(IN) :: Gamma_old(0:(N_ALL_NEIGHBOURS_UNIT_CELL), &
                                         & discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % SUBBANDS)
  COMPLEX(REAL64), INTENT(IN) :: Gamma_new(0:(N_ALL_NEIGHBOURS_UNIT_CELL), &
                                         & discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % SUBBANDS)
#elif BASIS_MODE == HELICAL_BASIS || BASIS_MODE == TRANSFORM_BASIS
  COMPLEX(REAL64), INTENT(IN) :: Gamma_old(discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % SUBBANDS)
  COMPLEX(REAL64), INTENT(IN) :: Gamma_new(discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % SUBBANDS)
#endif
  REAL(REAL64), INTENT(IN) :: Charge_dens(discretization % derived % DIM_POSITIVE_K, discretization % SUBBANDS)
  REAL(REAL64), INTENT(IN) :: Charge_dens_new(discretization % derived % DIM_POSITIVE_K, discretization % SUBBANDS)
  REAL(REAL64), INTENT(INOUT) :: gamma_max_error_prev, gamma_max_error, charge_max_error_prev, charge_max_error
  INTEGER(INT32), INTENT(IN) :: sc_iter

  gamma_max_error_prev = gamma_max_error
  charge_max_error_prev = charge_max_error
  gamma_max_error = 0.
  charge_max_error = 0.
  !Here we check whether convergence was reached
  sc_flag = .FALSE.
  gamma_max_error = MAXVAL(ABS(Gamma_new - Gamma_old))
  charge_max_error = MAXVAL(ABS(Charge_dens - Charge_dens_new))
  IF (gamma_max_error < self_consistency % gamma_eps_convergence .AND. charge_max_error < self_consistency % charge_eps_convergence) THEN
    sc_flag = .TRUE.
  END IF

  !Change Broyden mixing parameter if simulation diverges between iterations
  !To avoid oscillations near convergence
  IF (ABS(gamma_max_error) > ABS(gamma_max_error_prev) .AND. (sc_iter > 1)) THEN
    !PRINT*, "Adapted sc_alpha = ", sc_alpha
    WRITE (log_string, '(a, E15.5)') "Divergent iteration. Adapted sc_alpha: ", self_consistency % sc_alpha
    LOG_ABNORMAL(log_string)
    self_consistency % sc_alpha = self_consistency % sc_alpha * self_consistency % sc_alpha_adapt
  END IF
END SUBROUTINE CHECK_CONVERGENCE

SUBROUTINE FLATTEN_FOR_BROYDEN(Gamma_old, Gamma_new, Charge_dens, Charge_dens_new, Broyden_vector_new, Broyden_vector, broyden_length, discretization)
  IMPLICIT NONE
  TYPE(discretization_t), INTENT(IN) :: discretization
#if BASIS_MODE == SPIN_ORBITAL_BASIS
  COMPLEX(REAL64), INTENT(IN) :: Gamma_old(0:(N_ALL_NEIGHBOURS_UNIT_CELL), &
                                          & discretization % derived % DIM_POSITIVE_K, &
                                          & discretization % derived % DIM_POSITIVE_K, &
                                          & discretization % SUBBANDS)
  COMPLEX(REAL64), INTENT(IN) :: Gamma_new(0:(N_ALL_NEIGHBOURS_UNIT_CELL), &
                                          & discretization % derived % DIM_POSITIVE_K, &
                                          & discretization % derived % DIM_POSITIVE_K, &
                                          & discretization % SUBBANDS)
#elif BASIS_MODE == HELICAL_BASIS || BASIS_MODE == TRANSFORM_BASIS
  COMPLEX(REAL64), INTENT(IN) :: Gamma_old(discretization % derived % DIM_POSITIVE_K, &
                                          & discretization % derived % DIM_POSITIVE_K, &
                                          & discretization % SUBBANDS)
  COMPLEX(REAL64), INTENT(IN) :: Gamma_new(discretization % derived % DIM_POSITIVE_K, &
                                          & discretization % derived % DIM_POSITIVE_K, &
                                          & discretization % SUBBANDS)
#endif
  REAL(REAL64), INTENT(IN) :: Charge_dens(discretization % derived % DIM_POSITIVE_K, discretization % SUBBANDS)
  REAL(REAL64), INTENT(IN) :: Charge_dens_new(discretization % derived % DIM_POSITIVE_K, discretization % SUBBANDS)
  INTEGER(INT32), INTENT(IN) :: broyden_length
  REAL(REAL64), INTENT(OUT) :: Broyden_vector_new(broyden_length)
  REAL(REAL64), INTENT(OUT) :: Broyden_vector(broyden_length)

  INTEGER(INT32) :: band, spin1, spin2, orb, n, lat, broyden_index
  INTEGER(INT32) :: broyden_index_new

  INTEGER(INT32) :: i_band, j_band, neigh
  broyden_index = 1
#if BASIS_MODE == SPIN_ORBITAL_BASIS
  DO band = 1, discretization % SUBBANDS
    DO i_band = 1, discretization % derived % DIM_POSITIVE_K
      DO j_band = 1, discretization % derived % DIM_POSITIVE_K
        DO neigh = 0, N_ALL_NEIGHBOURS_UNIT_CELL
          Broyden_vector(broyden_index) = REAL(Gamma_old(neigh, i_band, j_band, band))
          Broyden_vector_new(broyden_index) = REAL(Gamma_new(neigh, i_band, j_band, band))
          broyden_index = broyden_index + 1

          Broyden_vector(broyden_index) = AIMAG(Gamma_old(neigh, i_band, j_band, band))
          Broyden_vector_new(broyden_index) = AIMAG(Gamma_new(neigh, i_band, j_band, band))
          broyden_index = broyden_index + 1
        END DO
      END DO
    END DO
  END DO
#elif BASIS_MODE == HELICAL_BASIS || BASIS_MODE == TRANSFORM_BASIS
  DO band = 1, discretization % SUBBANDS
    DO i_band = 1, discretization % derived % DIM_POSITIVE_K
      DO j_band = 1, discretization % derived % DIM_POSITIVE_K
        Broyden_vector(broyden_index) = REAL(Gamma_old(i_band, j_band, band))
        Broyden_vector_new(broyden_index) = REAL(Gamma_new(i_band, j_band, band))
        broyden_index = broyden_index + 1

        Broyden_vector(broyden_index) = AIMAG(Gamma_old(i_band, j_band, band))
        Broyden_vector_new(broyden_index) = AIMAG(Gamma_new(i_band, j_band, band))
        broyden_index = broyden_index + 1
      END DO
    END DO
  END DO

#endif

  !Must be +1!!!
  DO band = 1, discretization % SUBBANDS
    DO n = 1, discretization % derived % DIM_POSITIVE_K
      Broyden_vector(broyden_index) = Charge_dens(n, band)
      Broyden_vector_new(broyden_index) = Charge_dens_new(n, band)
      broyden_index = broyden_index + 1
    END DO
  END DO

  !Sanity check
  IF (broyden_index - 1 /= broyden_length) THEN
    WRITE (log_string, *) 'Broyden index - 1 /= delta_real_elems', broyden_index - 1, broyden_length
    LOG_ERROR(log_string)
  END IF
END SUBROUTINE FLATTEN_FOR_BROYDEN

SUBROUTINE RESHAPE_FROM_BROYDEN(Gamma_SC, Charge_dens, Broyden_vector, broyden_length, discretization)
  IMPLICIT NONE
  TYPE(discretization_t), INTENT(IN) :: discretization
#if BASIS_MODE == SPIN_ORBITAL_BASIS
  COMPLEX(REAL64), INTENT(OUT) :: Gamma_SC(0:(N_ALL_NEIGHBOURS_UNIT_CELL), &
                                         & discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % SUBBANDS)
#elif BASIS_MODE == HELICAL_BASIS || BASIS_MODE == TRANSFORM_BASIS
  COMPLEX(REAL64), INTENT(OUT) :: Gamma_SC(discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % derived % DIM_POSITIVE_K, &
                                         & discretization % SUBBANDS)
#endif
  REAL(REAL64), INTENT(OUT) :: Charge_dens(discretization % derived % DIM_POSITIVE_K, discretization % SUBBANDS)
  INTEGER(INT32), INTENT(IN) :: broyden_length
  REAL(REAL64), INTENT(IN) :: Broyden_vector(broyden_length)

  INTEGER(INT32) :: band, spin1, spin2, orb, n, lat, broyden_index
  INTEGER(INT32) :: i_band, j_band, neigh
  broyden_index = 1
#if BASIS_MODE == SPIN_ORBITAL_BASIS
  DO band = 1, discretization % SUBBANDS
    DO i_band = 1, discretization % derived % DIM_POSITIVE_K
      DO j_band = 1, discretization % derived % DIM_POSITIVE_K
        DO neigh = 0, N_ALL_NEIGHBOURS_UNIT_CELL
          Gamma_SC(neigh, i_band, j_band, band) = CMPLX(Broyden_vector(broyden_index), Broyden_vector(broyden_index + 1), KIND=REAL64)
          broyden_index = broyden_index + 2
        END DO
      END DO
    END DO
  END DO
#elif BASIS_MODE == HELICAL_BASIS || BASIS_MODE == TRANSFORM_BASIS
  DO band = 1, discretization % SUBBANDS
    DO i_band = 1, discretization % derived % DIM_POSITIVE_K
      DO j_band = 1, discretization % derived % DIM_POSITIVE_K
        Gamma_SC(i_band, j_band, band) = CMPLX(Broyden_vector(broyden_index), Broyden_vector(broyden_index + 1), KIND=REAL64)
        broyden_index = broyden_index + 2
      END DO
    END DO
  END DO
#endif

  DO band = 1, discretization % SUBBANDS
    DO n = 1, discretization % derived % DIM_POSITIVE_K
      Charge_dens(n, band) = Broyden_vector(broyden_index)
      broyden_index = broyden_index + 1
    END DO
  END DO

  !Sanity check
  IF (broyden_index - 1 /= broyden_length) THEN
    WRITE (log_string, *) 'Broyden index - 1 /= delta_real_elems', broyden_index - 1, broyden_length
    LOG_ERROR(log_string)
  END IF

END SUBROUTINE

END MODULE self_consistency
