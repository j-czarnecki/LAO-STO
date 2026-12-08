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

MODULE local_integrand
use, intrinsic :: iso_fortran_env, only: real64, int8, int16, int32, int64
USE parameters
USE utilities
USE hamiltonians
USE types
USE neighbours
USE logger
IMPLICIT NONE
CONTAINS

SUBROUTINE GET_LOCAL_CHARGE_AND_DELTA(Hamiltonian_const, Gamma_SC, Charge_dens, k1, k2,&
                                     & Delta_local, Charge_dens_local, discretization, physical_params)
  IMPLICIT NONE
  TYPE(discretization_t), INTENT(IN) :: discretization
  TYPE(physical_params_t), INTENT(IN) :: physical_params
  COMPLEX(REAL64), INTENT(IN) :: Hamiltonian_const(discretization % derived % DIM, &
                                             & discretization % derived % DIM)
  REAL(REAL64), INTENT(IN) :: k1, k2
#if BASIS_MODE == SPIN_ORBITAL_BASIS
  COMPLEX(REAL64), INTENT(IN) :: Gamma_SC(0:(N_ALL_NEIGHBOURS_UNIT_CELL), &
                                        & discretization % derived % DIM_POSITIVE_K, &
                                        & discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64), INTENT(OUT) :: Delta_local(0:(N_ALL_NEIGHBOURS_UNIT_CELL), &
                                            & discretization % derived % DIM_POSITIVE_K, &
                                            & discretization % derived % DIM_POSITIVE_K)
#elif BASIS_MODE == HELICAL_BASIS
  COMPLEX(REAL64), INTENT(IN) :: Gamma_SC(discretization % derived % DIM_POSITIVE_K, &
                                        & discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64), INTENT(OUT) :: Delta_local(discretization % derived % DIM_POSITIVE_K, &
                                            & discretization % derived % DIM_POSITIVE_K)
#elif BASIS_MODE == TRANSFORM_BASIS
  ! When transformation is performed, input Gamma_SC is defined in helical basis,
  ! but the output is produced in the spin-orbital basis.
  COMPLEX(REAL64), INTENT(IN) :: Gamma_SC(discretization % derived % DIM_POSITIVE_K, &
                                        & discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64), INTENT(OUT) :: Delta_local(0:(N_ALL_NEIGHBOURS_UNIT_CELL), &
                                            & discretization % derived % DIM_POSITIVE_K, &
                                            & discretization % derived % DIM_POSITIVE_K)

#endif
  COMPLEX(REAL64) :: U_transformation(discretization % derived % DIM, &
                                & discretization % derived % DIM)
  REAL(REAL64), INTENT(IN) :: Charge_dens(discretization % derived % DIM_POSITIVE_K)
  REAL(REAL64), INTENT(OUT) :: Charge_dens_local(discretization % derived % DIM_POSITIVE_K)

  COMPLEX(REAL64) :: Hamiltonian(discretization % derived % DIM, &
                            & discretization % derived % DIM)

  REAL(REAL64) :: Energies(discretization % derived % DIM)
  REAL(REAL64) :: kx, ky

  !Transform from graphene reciprocal lattice to kx and ky
  kx = k1 * COS(k2)
  ky = k1 * SIN(k2)

  Energies(:) = 0.
  Hamiltonian(:, :) = CMPLX(0., 0., KIND=REAL64)
  U_transformation(:, :) = CMPLX(0., 0., KIND=REAL64)
  CALL COMPUTE_K_DEPENDENT_TERMS(Hamiltonian, kx, ky, discretization, physical_params)
  Hamiltonian = Hamiltonian_const + Hamiltonian
#if BASIS_MODE == SPIN_ORBITAL_BASIS
  CALL COMPUTE_INTERACTIONS(Hamiltonian, kx, ky, Charge_dens, Gamma_SC, discretization, physical_params)
#elif BASIS_MODE == HELICAL_BASIS
  CALL COMPUTE_INTERACTIONS_BAND_BASIS(Hamiltonian, kx, ky, Charge_dens, Gamma_SC, discretization, physical_params)
#endif
  Hamiltonian = 0.5 * Hamiltonian
  CALL COMPUTE_CONJUGATE_ELEMENTS(Hamiltonian, discretization % derived % DIM) !This is not needed, since ZHEEV takes only upper triangle
  CALL DIAGONALIZE_GENERALIZED(Hamiltonian, Energies, U_transformation, discretization % derived % DIM)
  !After DIAGONALIZE HERMITIAN, U contains eigenvectors, so it corresponds to transformation matrix U

  !Here it has to be set to zero, to avoid artifacts from previous iteration / chunk
  Delta_local = CMPLX(0., 0., KIND=REAL64)
  !Self - consistent delta calculation
#if BASIS_MODE == SPIN_ORBITAL_BASIS
  CALL ACCUMULATE_DELTA_REAL_SPACE(Delta_local, physical_params % subband_params % J_tensor % Values, &
    & physical_params % subband_params % J_tensor % Column_indices, &
    & physical_params % subband_params % J_tensor % Row_indices, &
    & U_transformation, Energies, kx, ky, discretization, &
    & physical_params % subband_params % J_tensor % n_nonzero, physical_params % external % T)
#elif BASIS_MODE == HELICAL_BASIS
  CALL ACCUMULATE_DELTA_K_SPACE(Delta_local, physical_params % subband_params % J_tensor % Values, &
    & physical_params % subband_params % J_tensor % Column_indices, &
    & physical_params % subband_params % J_tensor % Row_indices, &
    & U_transformation, Energies, kx, ky, discretization, &
    & physical_params % subband_params % J_tensor % n_nonzero, physical_params % external % T)
#elif BASIS_MODE == TRANSFORM_BASIS
  CALL ACCUMULATE_GAMMA_HELICAL_TO_SPIN_ORBITAL_TRANSFORMED(Gamma_SC, Charge_dens, Hamiltonian_const, &
                                                          & kx, ky, physical_params, discretization, &
                                                          & Delta_local, Charge_dens_local)
#endif
  !Here it has to be set to zero, to avoid artifacts from previous iteration / chunk
  Charge_dens_local = 0.
  !Charge density calculation
#if BASIS_MODE == SPIN_ORBITAL_BASIS || BASIS_MODE == HELICAL_BASIS
  CALL ACCUMULATE_CHARGE_DENSITY(Charge_dens_local, U_transformation, Energies, discretization, physical_params % external % T)
#endif
  !Multiplication by the Jacobian
  Delta_local = Delta_local * k1
  Charge_dens_local = Charge_dens_local * k1
END SUBROUTINE GET_LOCAL_CHARGE_AND_DELTA

!dir$ attributes forceinline :: ACCUMULATE_DELTA_REAL_SPACE
SUBROUTINE ACCUMULATE_DELTA_REAL_SPACE(Delta, Values_j_tensor, Column_indeces_j_tensor, Row_indeces_j_tensor,&
                                             & U, Energies, kx, ky, discretization, nonzero_j_tensor, T)
  !! This subroutine computes integrand
  !! <c_{kl\sigma_1} c_{kl\sigma_2}> * exp(i \vec{k} \vec{\delta_{ij}})
  !! For i,j sites being nearest neighbours.
  IMPLICIT NONE
  TYPE(discretization_t), INTENT(IN) :: discretization
  INTEGER(INT32), INTENT(IN) :: nonzero_j_tensor
  COMPLEX(REAL64), INTENT(INOUT) :: Delta(0:(N_ALL_NEIGHBOURS_UNIT_CELL), &
                                    & discretization % derived % DIM_POSITIVE_K, &
                                    & discretization % derived % DIM_POSITIVE_K) !! Accumulator for integrand
  REAL(REAL64), INTENT(IN) :: Values_j_tensor(nonzero_j_tensor) !! Nonzero values of the interaction tensor
  INTEGER(INT32), INTENT(IN) :: Column_indeces_j_tensor(nonzero_j_tensor) !! Column indeces of nonzero elements of the interaction tensor
  INTEGER(INT32), INTENT(IN) :: Row_indeces_j_tensor(discretization % derived % DIM_POSITIVE_K**2 + 1) !! Indeces of elements in
                                                                                                       !! Values_j_tensor/Column_indeces_j_tensor that start
                                                                                                       !! a new row.
  COMPLEX(REAL64), INTENT(IN) :: U(discretization % derived % DIM, &
                                 & discretization % derived % DIM) !! Unitary matrix that diagonalizes the Hamiltonian - from ZGEEV
  REAL(REAL64), INTENT(IN) :: Energies(discretization % derived % DIM) !! Energies for given wavevector
  REAL(REAL64), INTENT(IN) :: kx, ky !! Wavevector coordinates
  REAL(REAL64), INTENT(IN) :: T !! Temperature

  INTEGER(INT32) :: neigh !! neighbor index for phases array
  INTEGER(INT32) :: n !! Index for summation of U transformation matrix
  INTEGER(INT32) :: row, col !! Postion in the Hamiltonian based on degrees of freedom indeces
  REAL(REAL64) :: occupation_electron, occupation_hole !! Occupation of a given (n-th) energy level
  COMPLEX(REAL64) :: average_pairing, average_energy
  COMPLEX(REAL64) :: Phases(0:(N_ALL_NEIGHBOURS_UNIT_CELL)) !! Phase factors for subsequent neighbours

  INTEGER(INT32) :: i, j
  INTEGER(INT32) :: Dematricized_indeces_first(2) !! Two-tuple of band indeces (\alpha, \beta) from the row index of interaction tensor.
  INTEGER(INT32) :: Dematricized_indeces_second(2) !! Two-tuple of band indeces (\gamma, \delta) from the column index of interaction tensor.

  CALL COMPUTE_NEIGHBOURS_PAIRINGS(Phases, kx, ky)
  ! Phases(0) = 1  ! Onsite coupling
  ! CALL COMPUTE_NEAREST_PAIRINGS(Phases(1:N_NEAREST_NEIGHBOURS), kx, ky, N_NEAREST_NEIGHBOURS)
  ! CALL COMPUTE_NEXT_PAIRINGS(Phases(N_NEAREST_NEIGHBOURS + 1:), kx, ky, N_NEXT_NEIGHBOURS)

  DO n = 1, discretization % derived % DIM_POSITIVE_K
    occupation_electron = fd_distribution(Energies(n), 0d0, T)
    occupation_hole = 1.0 - fd_distribution(-Energies(discretization % derived % DIM_POSITIVE_K + n), 0d0, T)

    DO i = 1, discretization % derived % DIM_POSITIVE_K**2 !! Loop over all rows of tensor
      Dematricized_indeces_first = get_dematricized_indeces(i, discretization % derived % DIM_POSITIVE_K)
      DO j = Row_indeces_j_tensor(i), Row_indeces_j_tensor(i + 1) - 1 !! Loop over all columns of tensor
        Dematricized_indeces_second = get_dematricized_indeces(Column_indeces_j_tensor(j), discretization % derived % DIM_POSITIVE_K)
        row = Dematricized_indeces_second(1) + discretization % derived % DIM_POSITIVE_K
        col = Dematricized_indeces_second(2)
        average_pairing = CONJG(U(row, n)) * U(col, n) * occupation_electron + &
          & CONJG(U(row, discretization % derived % DIM_POSITIVE_K + n)) * U(col, discretization % derived % DIM_POSITIVE_K + n) * occupation_hole
        average_energy = Values_j_tensor(j) * average_pairing
        !! Calculating for each neighbour
        DO neigh = 0, N_ALL_NEIGHBOURS_UNIT_CELL
          Delta(neigh, Dematricized_indeces_first(1), Dematricized_indeces_first(2)) = &
            & Delta(neigh, Dematricized_indeces_first(1), Dematricized_indeces_first(2)) + &
            & average_energy * Phases(neigh)
        END DO
      END DO
    END DO ! Loop over elements of pairing matrix
  END DO ! Transformation matrix loop

END SUBROUTINE ACCUMULATE_DELTA_REAL_SPACE

!SUBROUTINES for interaction tensor expressed in band basis
!dir$ attributes forceinline :: ACCUMULATE_DELTA_K_SPACE
SUBROUTINE ACCUMULATE_DELTA_K_SPACE(Delta, Values_j_tensor, Column_indeces_j_tensor, Row_indeces_j_tensor, &
                                     & U, Energies, kx, ky, discretization, nonzero_j_tensor, T)
  !! This subroutine computes integrand <c_{-k \gamma}^\dag c_{k \delta}>,
  !! where \gamma and \delta are band indeces.
  !! It is calculated based on assumption that interaction tensor V^{\alpha \beta \gamma \delta}
  !! is independent of the wavevector.
  !! As a result it updates the accumulator for anomalous averages (Delta).
  IMPLICIT NONE
  TYPE(discretization_t), INTENT(IN) :: discretization !! Discretization parameters
  INTEGER(INT32), INTENT(IN) :: nonzero_j_tensor !! Number of non-zero elements in the interaction tensor
  COMPLEX(REAL64), INTENT(INOUT) :: Delta(discretization % derived % DIM_POSITIVE_K, &
                                        & discretization % derived % DIM_POSITIVE_K) !! Accumulator for integrand
  REAL(REAL64), INTENT(IN) :: Values_j_tensor(nonzero_j_tensor) !! Nonzero values of the interaction tensor
  INTEGER(INT32), INTENT(IN) :: Column_indeces_j_tensor(nonzero_j_tensor) !! Column indeces of nonzero elements of the interaction tensor
  INTEGER(INT32), INTENT(IN) :: Row_indeces_j_tensor(discretization % derived % DIM_POSITIVE_K**2 + 1) !! Indeces of elements in
                                                                                                       !! Values_j_tensor/Column_indeces_j_tensor that start
                                                                                                       !! a new row.
  COMPLEX(REAL64), INTENT(IN) :: U(discretization % derived % DIM, &
                                 & discretization % derived % DIM) !! Unitary matrix that diagonalizes the interacting Hamiltonian
  REAL(REAL64), INTENT(IN) :: Energies(discretization % derived % DIM) !! Energies for given wavevector
  REAL(REAL64), INTENT(IN) :: kx, ky !! Wavevector coordinates
  REAL(REAL64), INTENT(IN) :: T !! Temperature

  INTEGER(INT32) :: i, j, k, l !! Band indeces
  INTEGER(INT32) :: Dematricized_indeces_first(2) !! Two-tuple of band indeces (\alpha, \beta) from the row index of interaction tensor.
  INTEGER(INT32) :: Dematricized_indeces_second(2) !! Two-tuple of band indeces (\gamma, \delta) from the column index of interaction tensor.
  INTEGER(INT32) :: n !! Column from unitary matrix that diagonalizes full Hamiltonian with interaction.
  INTEGER(INT32) :: row, col !! Postion in the Hamiltonian/unitary matrix.
  REAL(REAL64) :: occupation_electron, occupation_hole !! Occupation of a given (n-th) energy level.
  COMPLEX(REAL64) :: average_pairing !! Average pairing for a given (n-th) energy level.
  COMPLEX(REAL64) :: average_energy !! Average pairing multiplied by tensor elemment i.e. "energy".

  DO n = 1, discretization % derived % DIM_POSITIVE_K
    occupation_electron = fd_distribution(Energies(n), 0d0, T)
    occupation_hole = 1.0 - fd_distribution(-Energies(discretization % derived % DIM_POSITIVE_K + n), 0d0, T)

    DO i = 1, discretization % derived % DIM_POSITIVE_K**2 !! Loop over all rows of tensor
      Dematricized_indeces_first = get_dematricized_indeces(i, discretization % derived % DIM_POSITIVE_K)
      DO j = Row_indeces_j_tensor(i), Row_indeces_j_tensor(i + 1) - 1 !! Loop over all columns of tensor
        Dematricized_indeces_second = get_dematricized_indeces(Column_indeces_j_tensor(j), discretization % derived % DIM_POSITIVE_K)
        row = Dematricized_indeces_second(1) + discretization % derived % DIM_POSITIVE_K
        col = Dematricized_indeces_second(2)
        average_pairing = CONJG(U(row, n)) * U(col, n) * occupation_electron + &
          & CONJG(U(row, discretization % derived % DIM_POSITIVE_K + n)) * U(col, discretization % derived % DIM_POSITIVE_K + n) * occupation_hole
        average_energy = Values_j_tensor(j) * average_pairing

        Delta(Dematricized_indeces_first(1), Dematricized_indeces_first(2)) = &
          & Delta(Dematricized_indeces_first(1), Dematricized_indeces_first(2)) + average_energy
      END DO
    END DO ! Loop over elements of pairing matrix
  END DO ! Transformation matrix loop

END SUBROUTINE ACCUMULATE_DELTA_K_SPACE

!dir$ attributes forceinline :: ACCUMULATE_CHARGE_DENSITY
SUBROUTINE ACCUMULATE_CHARGE_DENSITY(Charge, U, Energies, discretization, T)
  !! This subroutine computes integrand
  !! <c_{kl\sigma}^\dag c_{kl\sigma}>
  IMPLICIT NONE
  TYPE(discretization_t), INTENT(IN) :: discretization !! Discretizatin parameters
  REAL(REAL64), INTENT(INOUT) :: Charge(discretization % derived % DIM_POSITIVE_K) !! Accumulator for integrand of charge density
  COMPLEX(REAL64), INTENT(IN) :: U(discretization % derived % DIM, discretization % derived % DIM) !! Unitary matrix that diagonalizes the Hamiltonian - from ZGEEV
  REAL(REAL64), INTENT(IN) :: Energies(discretization % derived % DIM) !! Energies for given wavevector
  REAL(REAL64), INTENT(IN) :: T !! Temperature

  INTEGER(INT32) :: n, m !! Index for summation of U transformation matrix

  DO m = 1, discretization % derived % DIM_POSITIVE_K
    DO n = 1, discretization % derived % DIM_POSITIVE_K
      Charge(m) = Charge(m) + REAL(U(m, n) * CONJG(U(m, n)), KIND=8) * fd_distribution(Energies(n), 0d0, T) + &
      & REAL(U(m, discretization % derived % DIM_POSITIVE_K + n) * CONJG(U(m, discretization % derived % DIM_POSITIVE_K + n)), KIND=8) * &
      & (1.-fd_distribution(-Energies(discretization % derived % DIM_POSITIVE_K + n), 0d0, T))
    END DO
  END DO

END SUBROUTINE ACCUMULATE_CHARGE_DENSITY

SUBROUTINE ACCUMULATE_GAMMA_HELICAL_TO_SPIN_ORBITAL_TRANSFORMED(Gamma_SC, Charge_dens, Hamiltonian_const, kx, ky, physical, &
                                                           & discretization, Gamma_SC_spin_orbital_local, &
                                                           & Charge_dens_spin_orbital_local)
  TYPE(discretization_t), INTENT(IN) :: discretization
  TYPE(physical_params_t), INTENT(IN) :: physical
  COMPLEX(REAL64), INTENT(IN) :: Hamiltonian_const(discretization % derived % DIM, &
                                                 & discretization % derived % DIM)
  REAL(REAL64), INTENT(INOUT) :: kx, ky
  COMPLEX(REAL64), INTENT(IN) :: Gamma_SC(discretization % derived % DIM_POSITIVE_K, &
                                        & discretization % derived % DIM_POSITIVE_K)
  REAL(REAL64), INTENT(IN) :: Charge_dens(discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64), INTENT(OUT) :: Gamma_SC_spin_orbital_local(0:(N_ALL_NEIGHBOURS_UNIT_CELL), &
                                                            & discretization % derived % DIM_POSITIVE_K, &
                                                            & discretization % derived % DIM_POSITIVE_K)
  REAL(REAL64), INTENT(OUT) :: Charge_dens_spin_orbital_local(discretization % derived % DIM_POSITIVE_K)

  COMPLEX(REAL64) :: Gamma_K_spin_orbital(discretization % derived % DIM_POSITIVE_K, &
                                        & discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64) :: Delta_anomalous_k_local(discretization % derived % DIM_POSITIVE_K, &
                                           & discretization % derived % DIM_POSITIVE_K)

  COMPLEX(REAL64) :: Hamiltonian(discretization % derived % DIM, &
                               & discretization % derived % DIM)
  COMPLEX(REAL64) :: U_electron(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64) :: U_electron_conjugate_transposed(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64) :: U_hole(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64) :: U_hole_conjugate_transposed(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64) :: Phases(0:(N_ALL_NEIGHBOURS_UNIT_CELL)) !! Phase factors for subsequent neighbours
  REAL(REAL64) :: Energies(discretization % derived % DIM)
  INTEGER(INT32) :: a, b, c, d
  INTEGER(INT32) :: a_prime, b_prime, c_prime, d_prime
  INTEGER(INT32) :: i_crs, j_crs
  INTEGER(INT32) :: neigh
  INTEGER(INT32) :: Dematricized_indeces_first(2) !! Two-tuple of band indeces (\alpha, \beta) from the row index of interaction tensor.
  INTEGER(INT32) :: Dematricized_indeces_second(2) !! Two-tuple of band indeces (\gamma, \delta) from the column index of interaction tensor.

  Energies(:) = 0.
  Hamiltonian(:, :) = CMPLX(0., 0., KIND=REAL64)

  CALL COMPUTE_NEIGHBOURS_PAIRINGS(Phases, kx, ky)
  Phases = CONJG(Phases)

  CALL GET_GAMMA_K_ORIG_BASIS(Gamma_K_spin_orbital, Gamma_SC, U_electron, U_hole, &
                            & Hamiltonian_const, kx, ky, &
                            & physical, discretization)
  DO neigh = 0, N_ALL_NEIGHBOURS_UNIT_CELL
    Gamma_SC_spin_orbital_local(neigh, :, :) = Gamma_K_spin_orbital(:, :) * Phases(neigh)
  END DO

  ! CALL GET_SPIN_ORBITAL_HAMILTONIAN_WITH_SC(Hamiltonian, Hamiltonian_const, Gamma_K_spin_orbital, &
  !                                         & kx, ky, discretization, physical)
  ! CALL CALCULATE_ANOMALOUS_AVERAGES(Hamiltonian, Delta_anomalous_k_local, discretization, physical)

  ! ASSOCIATE (Column_indeces_j_tensor => physical % subband_params % J_tensor % Column_indices, &
  !         & Row_indeces_j_tensor => physical % subband_params % J_tensor % Row_indices, &
  !         & Values_j_tensor => physical % subband_params % J_tensor % Values, &
  !         & nonzero_j_tensor => physical % subband_params % J_tensor % n_nonzero)

  !   CALL GET_GAMMA_INTEGRAND_SPIN_ORBITAL_BASIS(Gamma_SC_spin_orbital_local, Values_j_tensor, Column_indeces_j_tensor, &
  !                                             & Row_indeces_j_tensor, nonzero_j_tensor, U_electron, U_hole, &
  !                                             & Delta_anomalous_k_local, kx, ky, discretization)
  ! END ASSOCIATE

  Charge_dens_spin_orbital_local = 0.0d0 ! Not used for now

END SUBROUTINE ACCUMULATE_GAMMA_HELICAL_TO_SPIN_ORBITAL_TRANSFORMED

! TEMPORARY - MOVE IT ELSEWHERE AFTER TESTS OF ROMBERG INTEGRATION IN REAL SPACE TRANSFORMATION
SUBROUTINE CHECK_SPECTRUM_EQUIVALENCE_IN_BOTH_BASES(Hamiltonian_const_band, Gamma_hellical, Gamma_spin_orbital, kx, ky, discretization, physical)
  TYPE(physical_params_t), INTENT(IN) :: physical
  TYPE(discretization_t), INTENT(IN) :: discretization
  COMPLEX(REAL64), INTENT(IN) :: Hamiltonian_const_band(discretization % derived % DIM, discretization % derived % DIM)
  COMPLEX(REAL64), INTENT(IN) :: Gamma_hellical(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64), INTENT(IN) :: Gamma_spin_orbital(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)

  REAL(REAL64), INTENT(INOUT) :: kx, ky

  COMPLEX(REAL64) :: Hamiltonian_spin_orbital(discretization % derived % DIM, discretization % derived % DIM)
  COMPLEX(REAL64) :: Hamiltonian_hellical(discretization % derived % DIM, discretization % derived % DIM)
  REAL(REAL64) :: Energies_spin_orbital(discretization % derived % DIM)
  REAL(REAL64) :: Energies_hellical(discretization % derived % DIM)
  REAL(REAL64) :: Charge_dens(discretization % derived % DIM_POSITIVE_K) !! Charge density per band

  INTEGER(INT32) :: n

  ! Compute spectrum with interation in spin-orbital basis
  CALL GET_SPIN_ORBITAL_HAMILTONIAN_WITH_SC(Hamiltonian_spin_orbital, Hamiltonian_const_band, Gamma_spin_orbital, &
                                          & kx, ky, discretization, physical)
  CALL DIAGONALIZE_HERMITIAN(Hamiltonian_spin_orbital, Energies_spin_orbital, discretization % derived % DIM)

  ! Compute spectrum with interaction in hellical basis
  Charge_dens = 0.0d0 ! Dummy value, not taken into account
  Hamiltonian_hellical = CMPLX(0.0d0, 0.0d0, KIND=REAL64)
  Hamiltonian_hellical = Hamiltonian_const_band
  CALL COMPUTE_K_DEPENDENT_TERMS(Hamiltonian_hellical, kx, ky, discretization, physical)
  CALL COMPUTE_INTERACTIONS_BAND_BASIS(Hamiltonian_hellical, kx, ky, Charge_dens, Gamma_hellical, discretization, physical)
  Hamiltonian_hellical = 0.5 * Hamiltonian_hellical

  CALL DIAGONALIZE_HERMITIAN(Hamiltonian_hellical, Energies_hellical, discretization % derived % DIM)

  DO n = 1, discretization % derived % DIM
    IF (ABS(ABS(Energies_spin_orbital(n) - Energies_hellical(n)) / Energies_spin_orbital(n)) > 1e-6) THEN

      WRITE (log_string, '(A, 2E15.5, 4(A, E15.5))') "Big difference in spectra in k point", kx, ky, &
        & " E_spin_orb = ", Energies_spin_orbital(n) / meV2au, &
        & " E_hellical = ", Energies_hellical(n) / meV2au, &
        & " Absolute err. = ", ABS(Energies_spin_orbital(n) - Energies_hellical(n)) / meV2au, &
        & " Relative err. = ", ABS(ABS(Energies_spin_orbital(n) - Energies_hellical(n)) / Energies_spin_orbital(n))
      LOG_ABNORMAL(log_string)
    END IF
  END DO

END SUBROUTINE CHECK_SPECTRUM_EQUIVALENCE_IN_BOTH_BASES

SUBROUTINE GET_GAMMA_K_ORIG_BASIS(Gamma_K_orig_basis, Gamma_SC, U_electron, U_hole, Hamiltonian_const_band, kx, ky, physical, discretization)
  !! Compute Gamma_K in the original spin-orbital-sublattice basis
  !! by transforming from the band basis using eigenvectors at k and -k
  IMPLICIT NONE
  TYPE(physical_params_t), INTENT(IN) :: physical
  TYPE(discretization_t), INTENT(IN) :: discretization
  COMPLEX(REAL64), INTENT(OUT) :: Gamma_K_orig_basis(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64), INTENT(OUT) :: U_electron(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64), INTENT(OUT) :: U_hole(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64), INTENT(IN) :: Hamiltonian_const_band(discretization % derived % DIM, discretization % derived % DIM)
  REAL(REAL64), INTENT(INOUT) :: kx, ky
  COMPLEX(REAL64), INTENT(IN) :: Gamma_SC(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)

  COMPLEX(REAL64) :: Gamma_minus_K_orig_basis(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64) :: Hamiltonian(discretization % derived % DIM, discretization % derived % DIM)
  COMPLEX(REAL64) :: Hamiltonian_electron(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64) :: Hamiltonian_hole(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64) :: U_elec_reversed(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64) :: U_check(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  REAL(REAL64) :: Energies_electron(discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64), ALLOCATABLE :: Trs_unitary(:, :)
  INTEGER(INT32) :: i, j
  INTEGER(INT32) :: maxval_idx
  REAL(REAL64) :: projection
  REAL(REAL64) :: random

  Hamiltonian = Hamiltonian_const_band
  CALL COMPUTE_K_DEPENDENT_TERMS(Hamiltonian, kx, ky, discretization, physical)
  CALL COMPUTE_CONJUGATE_ELEMENTS(Hamiltonian, discretization % derived % DIM) !This is not needed, since ZHEEV takes only upper triangle
  Hamiltonian = 0.5 * Hamiltonian

  !! Transforming the non-interacting Hamiltonian to diagonal (band) basis
  Hamiltonian_electron = Hamiltonian(:discretization % derived % DIM_POSITIVE_K, &
                                   & :discretization % derived % DIM_POSITIVE_K)

  CALL CHECK_MATRIX_HERMICITY(Hamiltonian_electron)

  CALL DIAGONALIZE_HERMITIAN(Hamiltonian_electron, Energies_electron, discretization % derived % DIM_POSITIVE_K)

  U_electron = Hamiltonian_electron
  CALL CHECK_MATRIX_UNITARITY(U_electron)

  !Removing phase ambiguity
  DO i = 1, discretization % derived % DIM_POSITIVE_K
    CALL RANDOM_NUMBER(random)
    maxval_idx = MAXLOC(ABS(U_electron(:, i))**2, DIM=1)
    U_electron(:, i) = U_electron(:, i) * CONJG(U_electron(maxval_idx, i)) / ABS(U_electron(maxval_idx, i)) * EXP(imag * 2 * PI * random)
  END DO
  CALL CHECK_MATRIX_UNITARITY(U_electron)

  ! Check orthogonality of eigenstates
  DO i = 1, discretization % derived % DIM_POSITIVE_K
    DO j = 1, discretization % derived % DIM_POSITIVE_K
      IF (i .ne. j) THEN
        projection = ABS(DOT_PRODUCT(U_electron(:, i), U_electron(:, j)))**2
        IF (projection > 1e-3) WRITE (*, *) "Electron orthogonality violated: ", projection
      END IF
    END DO
  END DO

  ! We have to enforce particle-hole symmetry analytically to avoid second diagonalization.
  ! This diagonalization would introduce random phases between U(k) and U(-k)
  ! and this will lead to random results.
  U_hole = apply_trs_to_states(U_electron)
  U_elec_reversed = apply_trs_to_states(U_hole)
  CALL CHECK_MATRIX_UNITARITY(U_hole)
  CALL CHECK_MATRIX_UNITARITY(U_elec_reversed)

  Trs_unitary = TRANSPOSE(get_trs_operator_unitary_part(discretization % derived % DIM_POSITIVE_K / 2))
  U_check = MATMUL(U_electron, TRANSPOSE(U_hole))

  CALL CHECK_MATRIX_EQUALITY(Trs_unitary, U_check)

  ! Transform back to spin-orbital-sublattice basis to get Hamiltonian elements
  Gamma_K_orig_basis(:, :) = MATMUL(U_electron, MATMUL(Gamma_SC, TRANSPOSE(U_hole)))
  Gamma_minus_K_orig_basis(:, :) = MATMUL(U_hole, MATMUL(Gamma_SC, TRANSPOSE(U_elec_reversed)))
  CALL CHECK_PAIRING_FERMIONIC_ANTISMMETRY(Gamma_K_orig_basis, Gamma_minus_K_orig_basis)

  CALL CHECK_SPECTRUM_EQUIVALENCE_IN_BOTH_BASES(Hamiltonian_const_band, Gamma_SC, Gamma_K_orig_basis, kx, ky, discretization, physical)

  ! ! Checking how U_electron and U_hole act on electron and hole hamiltonians and the order of energies
  ! Hamiltonian_electron = Hamiltonian(:discretization % derived % DIM_POSITIVE_K, &
  !                                  & :discretization % derived % DIM_POSITIVE_K)
  ! Hamiltonian_hole = Hamiltonian((discretization % derived % DIM_POSITIVE_K + 1):, &
  !                              & (discretization % derived % DIM_POSITIVE_K + 1):)

  ! Hamiltonian_electron = MATMUL(CONJG(TRANSPOSE(U_electron)), MATMUL(Hamiltonian_electron, U_electron))
  ! Hamiltonian_hole = MATMUL(TRANSPOSE(U_hole), MATMUL(Hamiltonian_hole, CONJG(U_hole)))

  ! DO i = 1, discretization % derived % DIM_POSITIVE_K
  !   DO j = 1, discretization % derived % DIM_POSITIVE_K
  !     IF ((i .ne. j) .and. (ABS(Hamiltonian_electron(i, j)) > 1e-6 .or. ABS(Hamiltonian_hole(i, j)) > 1e-6)) THEN
  !       WRITE (log_string, *) "Hamiltonian is not diagonal", i, j, ABS(Hamiltonian_electron(i, j)), ABS(Hamiltonian_hole(i, j))
  !       LOG_ABNORMAL(log_string)
  !     END IF
  !   END DO
  !   WRITE (log_string, *) i, Hamiltonian_electron(i, i) / meV2au, Hamiltonian_hole(i, i) / meV2au
  !   LOG_INFO(log_string)
  ! END DO

END SUBROUTINE GET_GAMMA_K_ORIG_BASIS

SUBROUTINE CALCULATE_ANOMALOUS_AVERAGES(Hamiltonian, Delta_anomalous, discretization, physical)
  TYPE(discretization_t), INTENT(IN) :: discretization
  TYPE(physical_params_t), INTENT(IN) :: physical
  COMPLEX(REAL64), INTENT(INOUT) :: Hamiltonian(discretization % derived % DIM, &
                                           & discretization % derived % DIM)
  COMPLEX(REAL64), INTENT(OUT) :: Delta_anomalous(discretization % derived % DIM_POSITIVE_K, &
                                                & discretization % derived % DIM_POSITIVE_K)

  REAL(REAL64) :: Energies(discretization % derived % DIM)
  COMPLEX(REAL64) :: U(discretization % derived % DIM, &
                     & discretization % derived % DIM)
  REAL(REAL64) :: occupation_electron, occupation_hole
  INTEGER(INT32) :: n, m, l

  CALL DIAGONALIZE_HERMITIAN(Hamiltonian, Energies, discretization % derived % DIM)
  U = Hamiltonian

  ! Calculate anomalous averages through density matrix
  Delta_anomalous = CMPLX(0., 0., KIND=REAL64)
  DO l = 1, discretization % derived % DIM_POSITIVE_K
    occupation_electron = fd_distribution(Energies(discretization % derived % DIM_POSITIVE_K + l), 0d0, physical % external % T)
    occupation_hole = 1.0 - fd_distribution(-Energies(l), 0d0, physical % external % T)

    DO n = 1, discretization % derived % DIM_POSITIVE_K
      DO m = 1, discretization % derived % DIM_POSITIVE_K
        !TODO: Verify - I can add either minus sign or swap the n + DIM_POSITIVE with m (reverse the order of operators in expectation value)
        Delta_anomalous(n, m) = Delta_anomalous(n, m) + &
          & CONJG(U(n + discretization % derived % DIM_POSITIVE_K, l + discretization % derived % DIM_POSITIVE_K)) * &
          & U(m, l + discretization % derived % DIM_POSITIVE_K) * &
          & occupation_electron + &
          & CONJG(U(n + discretization % derived % DIM_POSITIVE_K, l)) * &
          & U(m, l) * &
          & occupation_hole
      END DO
    END DO
  END DO

END SUBROUTINE CALCULATE_ANOMALOUS_AVERAGES

SUBROUTINE GET_SPIN_ORBITAL_HAMILTONIAN_WITH_SC(Hamiltonian, Hamiltonian_const, Gamma_K_spin_orbital, kx, ky, discretization, physical)
  IMPLICIT NONE
  TYPE(discretization_t), INTENT(IN) :: discretization
  TYPE(physical_params_t), INTENT(IN) :: physical
  COMPLEX(REAL64), INTENT(IN) :: Hamiltonian_const(discretization % derived % DIM, &
                                                 & discretization % derived % DIM)
  COMPLEX(REAL64), INTENT(IN) :: Gamma_K_spin_orbital(discretization % derived % DIM_POSITIVE_K, &
                                        & discretization % derived % DIM_POSITIVE_K)
  REAL(REAL64), INTENT(INOUT) :: kx, ky
  COMPLEX(REAL64), INTENT(OUT) :: Hamiltonian(discretization % derived % DIM, &
                                            & discretization % derived % DIM)

  Hamiltonian = CMPLX(0.0d0, 0.0d0, KIND=REAL64)
  Hamiltonian = Hamiltonian_const
  CALL COMPUTE_K_DEPENDENT_TERMS(Hamiltonian, kx, ky, discretization, physical)
  Hamiltonian(:discretization % derived % DIM_POSITIVE_K, &
            & (discretization % derived % DIM_POSITIVE_K + 1):) = Gamma_K_spin_orbital
  CALL COMPUTE_CONJUGATE_ELEMENTS(Hamiltonian, discretization % derived % DIM)
  Hamiltonian = 0.5 * Hamiltonian

END SUBROUTINE GET_SPIN_ORBITAL_HAMILTONIAN_WITH_SC

SUBROUTINE GET_GAMMA_INTEGRAND_SPIN_ORBITAL_BASIS(Gamma_SC_spin_orbital_local, Values_j_tensor, Column_indeces_j_tensor, &
  & Row_indeces_j_tensor, nonzero_j_tensor, U_electron, U_hole, Delta_anomalous_k, kx, ky, discretization)
  TYPE(discretization_t), INTENT(IN) :: discretization
  INTEGER(INT32), INTENT(IN) :: nonzero_j_tensor
  REAL(REAL64), INTENT(IN) :: Values_j_tensor(nonzero_j_tensor) !! Nonzero values of the interaction tensor
  INTEGER(INT32), INTENT(IN) :: Column_indeces_j_tensor(nonzero_j_tensor) !! Column indeces of nonzero elements of the interaction tensor
  INTEGER(INT32), INTENT(IN) :: Row_indeces_j_tensor(discretization % derived % DIM_POSITIVE_K**2 + 1) !! Indeces of elements in
                                                                                                       !! Values_j_tensor/Column_indeces_j_tensor that start
                                                                                                       !! a new row.
  COMPLEX(REAL64), INTENT(IN) :: U_electron(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64), INTENT(IN) :: U_hole(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64), INTENT(IN) :: Delta_anomalous_k(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  REAL(REAL64), INTENT(IN) :: kx, ky
  COMPLEX(REAL64), INTENT(OUT) :: Gamma_SC_spin_orbital_local(0:(N_ALL_NEIGHBOURS_UNIT_CELL), &
                                                            & discretization % derived % DIM_POSITIVE_K, &
                                                            & discretization % derived % DIM_POSITIVE_K)

  INTEGER(INT32) :: a, b, c, d
  INTEGER(INT32) :: a_prime, b_prime, c_prime, d_prime
  INTEGER(INT32) :: i_crs, j_crs
  INTEGER(INT32) :: neigh
  INTEGER(INT32) :: Dematricized_indeces_first(2) !! Two-tuple of band indeces (\alpha, \beta) from the row index of interaction tensor.
  INTEGER(INT32) :: Dematricized_indeces_second(2) !! Two-tuple of band indeces (\gamma, \delta) from the column index of interaction tensor.

  COMPLEX(REAL64) :: Phases(0:(N_ALL_NEIGHBOURS_UNIT_CELL)) !! Phase factors for subsequent neighbours
  COMPLEX(REAL64) :: U_electron_conjugate_transposed(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)
  COMPLEX(REAL64) :: U_hole_conjugate_transposed(discretization % derived % DIM_POSITIVE_K, discretization % derived % DIM_POSITIVE_K)

  CALL COMPUTE_NEIGHBOURS_PAIRINGS(Phases, kx, ky)
  ! Phases(0) = 1  ! Onsite coupling
  ! CALL COMPUTE_NEAREST_PAIRINGS(Phases(1:N_NEAREST_NEIGHBOURS), kx, ky, N_NEAREST_NEIGHBOURS)
  ! CALL COMPUTE_NEXT_PAIRINGS(Phases(N_NEAREST_NEIGHBOURS + 1:), kx, ky, N_NEXT_NEIGHBOURS)
  ! Do not conjugate, as ACCUMULATE_DELTA_REAL_SPACE perform the inverse Fourier transform exactly
  ! like that.

  U_electron_conjugate_transposed = TRANSPOSE(CONJG(U_electron))
  U_hole_conjugate_transposed = TRANSPOSE(CONJG(U_hole))

  Gamma_SC_spin_orbital_local = CMPLX(0.0d0, 0.0d0, KIND=REAL64)

  DO a_prime = 1, discretization % derived % DIM_POSITIVE_K
    DO b_prime = 1, discretization % derived % DIM_POSITIVE_K
      DO c_prime = 1, discretization % derived % DIM_POSITIVE_K
        DO d_prime = 1, discretization % derived % DIM_POSITIVE_K

          DO i_crs = 1, discretization % derived % DIM_POSITIVE_K**2 !! Loop over all rows of tensor
            Dematricized_indeces_first = get_dematricized_indeces(i_crs, discretization % derived % DIM_POSITIVE_K)
            a = Dematricized_indeces_first(1)
            b = Dematricized_indeces_first(2)
            DO j_crs = Row_indeces_j_tensor(i_crs), Row_indeces_j_tensor(i_crs + 1) - 1 !! Loop over all columns of tensor
              Dematricized_indeces_second = get_dematricized_indeces(Column_indeces_j_tensor(j_crs), discretization % derived % DIM_POSITIVE_K)
              c = Dematricized_indeces_second(1)
              d = Dematricized_indeces_second(2)
              ! TODO: Verify - this can be not in tact with the operation I perform in
              ! TRANSFORM_GAMMA_K_TO_ORIG_BASIS, since there I calculate
              ! U(k) /Gamma U^T(-k) <--- notice the transposition
              Gamma_SC_spin_orbital_local(:, a_prime, b_prime) = Gamma_SC_spin_orbital_local(:, a_prime, b_prime) &
                & + (Values_j_tensor(j_crs) &
                & * U_electron(a_prime, a) * U_hole(b_prime, b) &
                & * U_electron_conjugate_transposed(c, c_prime) * U_hole_conjugate_transposed(d, d_prime) &
                & * Delta_anomalous_k(c_prime, d_prime))
            END DO
          END DO

        END DO
      END DO
    END DO
  END DO
  ! WRITE (log_string, *) "Max diff.: ", MAXVAL(ABS(Gamma_K_spin_orbital - Gamma_SC_spin_orbital_local(0, :, :))) / meV2au
  ! LOG_INFO(log_string)

  DO neigh = 0, N_ALL_NEIGHBOURS_UNIT_CELL
    Gamma_SC_spin_orbital_local(neigh, :, :) = Gamma_SC_spin_orbital_local(neigh, :, :) * Phases(neigh)
  END DO
END SUBROUTINE GET_GAMMA_INTEGRAND_SPIN_ORBITAL_BASIS

END MODULE local_integrand
