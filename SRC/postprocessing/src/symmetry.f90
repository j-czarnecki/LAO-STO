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
MODULE symmetry
use, intrinsic :: iso_fortran_env, only: real64, int8, int16, int32, int64
USE hamiltonians
USE parameters
USE utilities
USE writers
USE reader
USE integrate
USE local_integrand
USE self_consistency
USE logger
USE types
USE neighbours
IMPLICIT NONE
CONTAINS

! TODO: This should go through density matrix, not a simple transformation when in BAND_BASIS
SUBROUTINE CALCULATE_GAMMA_K(gamma)
  TYPE(post_gamma_k_t), INTENT(IN) :: gamma
  TYPE(sc_input_params_t) :: sc_input
  COMPLEX(REAL64), ALLOCATABLE :: Hamiltonian_const(:, :) !! k-indepndent and band-independent part of the Hamiltonian
  COMPLEX(REAL64), ALLOCATABLE :: Hamiltonian_const_band(:, :) !! k-independent, band-dependent Hamiltonian
  COMPLEX(REAL64), ALLOCATABLE :: Hamiltonian_dummy(:, :) !! This is only used to get matrix elements gamma that show up in the Hamiltonian
#if BASIS_MODE == SPIN_ORBITAL_BASIS
  COMPLEX(REAL64), ALLOCATABLE :: Gamma_SC(:, :, :, :) !! Supercondicting pairings read from a simulation
  COMPLEX(REAL64), ALLOCATABLE :: Gamma_K(:, :, :, :) !! Superconducting pairing, determined at given k point
  COMPLEX(REAL64), ALLOCATABLE :: Delta_local(:, :, :, :) !! Delta (pairing amplitudes) for given k point, integrand
#elif BASIS_MODE == HELICAL_BASIS
  COMPLEX(REAL64), ALLOCATABLE :: Gamma_SC(:, :, :)
  COMPLEX(REAL64), ALLOCATABLE :: Gamma_K_orig_basis(:, :) !! Superconducting pairing, determined at given k point
  COMPLEX(REAL64), ALLOCATABLE :: Delta_local(:, :, :) !! Delta (pairing amplitudes) for given k point, integrand
#elif BASIS_MODE == TRANSFORM_BASIS
  COMPLEX(REAL64), ALLOCATABLE :: Gamma_SC(:, :, :)
  COMPLEX(REAL64), ALLOCATABLE :: Gamma_K_orig_basis(:, :) !! Superconducting pairing, determined at given k point
  COMPLEX(REAL64), ALLOCATABLE :: Delta_local(:, :, :, :) !! Delta (pairing amplitudes) for given k point, integrand
#endif
  REAL(REAL64), ALLOCATABLE :: Charge_dens(:, :) !! Charge density read from a simulation
  REAL(REAL64), ALLOCATABLE :: Charge_dens_local(:, :) !! Charge density for given k point, integrand
  COMPLEX(REAL64), ALLOCATABLE :: U_electron(:, :)
  COMPLEX(REAL64), ALLOCATABLE :: U_hole(:, :)

  REAL(REAL64) :: k1, k2, kx, ky, kx_minus, ky_minus, dkx, dky
  INTEGER(INT32) :: i, j, n, m, band
  INTEGER(INT32) :: kx_steps, ky_steps
  INTEGER(INT32) :: orb, neigh, spin1, spin2, layer, lat, file_count
  INTEGER(INT32) :: orb_prime, band_prime
  INTEGER(INT32) :: row, col, row_inverse, col_inverse, row_nnn, col_nnn
  INTEGER(INT32) :: gamma_lat_index, gamma_spin_index
  INTEGER(INT32) :: i_band, j_band
  INTEGER(INT32) :: idx
  COMPLEX(REAL64) :: phase

  COMPLEX(REAL64) :: gamma_nn_12, gamma_nn_21, gamma_nnn
  INTEGER(INT32) :: n_triangle, j_phi, i_r
  REAL(REAL64) :: phi_k, r_k, r_max, dr

  CHARACTER(LEN=200) :: filename
  COMPLEX(REAL64), ALLOCATABLE :: File_unit_mapping(:, :, :)

  LOGICAL :: file_exists

  CALL GET_INPUT(TRIM(gamma % path)//"input.nml", sc_input)

  !Redefining step in radial and angular directions according to postprocessing parameters
  sc_input % discretization % derived % dr_k = R_K_MAX / gamma % Nk_points
  sc_input % discretization % derived % dphi_k = (PI / 3.0d0) / gamma % Nk_points  !Slicing every hexagon's triangle into the same number of phi steps

  ASSOCIATE (SUBLATTICES => sc_input % discretization % SUBLATTICES, &
         & SUBBANDS => sc_input % discretization % SUBBANDS, &
         & ORBITALS => sc_input % discretization % ORBITALS, &
         & TBA_DIM => sc_input % discretization % derived % TBA_DIM, &
         & DIM_POSITIVE_K => sc_input % discretization % derived % DIM_POSITIVE_K, &
         & DIM => sc_input % discretization % derived % DIM, &
         & LAYER_COUPLINGS => sc_input % discretization % derived % LAYER_COUPLINGS)

    ALLOCATE (Hamiltonian_const(DIM, DIM))
    ALLOCATE (Hamiltonian_const_band(DIM, DIM))
    ALLOCATE (Hamiltonian_dummy(DIM, DIM))
#if BASIS_MODE == SPIN_ORBITAL_BASIS
    ALLOCATE (Gamma_SC(0:(N_ALL_NEIGHBOURS_UNIT_CELL), DIM_POSITIVE_K, DIM_POSITIVE_K, SUBBANDS))
    ALLOCATE (Gamma_K(0:(N_ALL_NEIGHBOURS_UNIT_CELL), DIM_POSITIVE_K, DIM_POSITIVE_K, SUBBANDS))
    ALLOCATE (Delta_local(0:(N_ALL_NEIGHBOURS_UNIT_CELL), DIM_POSITIVE_K, DIM_POSITIVE_K, SUBBANDS))
#elif BASIS_MODE == HELICAL_BASIS
    ALLOCATE (Gamma_SC(DIM_POSITIVE_K, DIM_POSITIVE_K, SUBBANDS))
    ALLOCATE (Gamma_K_orig_basis(DIM_POSITIVE_K, DIM_POSITIVE_K))
    ALLOCATE (Delta_local(DIM_POSITIVE_K, DIM_POSITIVE_K, SUBBANDS))
#elif BASIS_MODE == TRANSFORM_BASIS
    ALLOCATE (Gamma_SC(DIM_POSITIVE_K, DIM_POSITIVE_K, SUBBANDS))
    ALLOCATE (Gamma_K_orig_basis(DIM_POSITIVE_K, DIM_POSITIVE_K))
    ALLOCATE (Delta_local(0:(N_ALL_NEIGHBOURS_UNIT_CELL), DIM_POSITIVE_K, DIM_POSITIVE_K, SUBBANDS))
#endif
    ALLOCATE (Charge_dens(DIM_POSITIVE_K, SUBBANDS))
    ALLOCATE (Charge_dens_local(DIM_POSITIVE_K, SUBBANDS))
    ALLOCATE (U_electron(DIM_POSITIVE_K, DIM_POSITIVE_K))
    ALLOCATE (U_hole(DIM_POSITIVE_K, DIM_POSITIVE_K))
    ALLOCATE (File_unit_mapping(DIM_POSITIVE_K, DIM_POSITIVE_K, SUBBANDS))
  END ASSOCIATE

  Hamiltonian_const = CMPLX(0., 0., KIND=REAL64)
  Hamiltonian_const_band = CMPLX(0., 0., KIND=REAL64)
  Gamma_SC = CMPLX(0., 0., KIND=REAL64)
  Charge_dens = 0.

  CALL GET_SAFE_GAMMA_SC(Gamma_SC, gamma % path, sc_input % discretization)
  CALL GET_SAFE_CHARGE_DENS(Charge_dens, gamma % path, sc_input % discretization)

  !Computing k-independent terms
  CALL COMPUTE_K_INDEPENDENT_TERMS(Hamiltonian_const, sc_input % discretization, sc_input % physical)

  !Opening all files I will write gammas to and create a mapping of file units to appropriate names
  file_count = 10
  DO i_band = 1, sc_input % discretization % derived % DIM_POSITIVE_K
    DO j_band = 1, sc_input % discretization % derived % DIM_POSITIVE_K
      DO band = 1, sc_input % discretization % SUBBANDS
        File_unit_mapping(i_band, j_band, band) = file_count
        WRITE (filename, "(3(A, I0))") "GammaK_i", i_band, "_j", j_band, "_band", band
        OPEN (unit=file_count, FILE=TRIM(gamma % path)//"OutputData/"//TRIM(filename)//".dat", FORM="FORMATTED", ACTION="WRITE")
        WRITE (file_count, '(A)') "#kx[1/a]   ky[1/a]    Re(H_{i,j})[meV]     Im(H_{i,j})[meV]    Re(Delta_neigh1)[meV]   Im(Delta_neigh1)[meV]   Re(Delta_neigh2)[meV] ..."
        file_count = file_count + 1
      END DO
    END DO
  END DO

  OPEN (unit=file_count, FILE=TRIM(gamma % path)//"OutputData/Discontinuities.dat", FORM="FORMATTED", ACTION="WRITE")

  ! Parallelize only for different R, since then we can guarantee continuity of eigenvectors along paths with constant R
  !$omp parallel private(n_triangle, j_phi, i_r, phi_k, r_max, dr, r_k, kx, ky, k1, k2, band, Hamiltonian_const_band, Charge_dens_local, Delta_local,&
  !$omp&                 orb, spin1, spin2, n, neigh, lat, orb_prime, band_prime, layer, file_count, row, col, &
  !$omp&                 gamma_spin_index, gamma_lat_index, Hamiltonian_dummy, gamma_nn_12, gamma_nn_21, gamma_nnn, &
  !$omp&                 i_band, j_band, U_electron, U_hole &
#if BASIS_MODE == HELICAL_BASIS || BASIS_MODE == TRANSFORM_BASIS
  !$omp&             ,   Gamma_K_orig_basis &
#endif
  !$omp&             )
  !$omp do schedule(dynamic, 1)
  DO i_r = 0, gamma % Nk_points
    DO n_triangle = -N_BZ_SECTIONS / 2, N_BZ_SECTIONS / 2 - 1
      DO j_phi = 0, gamma % Nk_points - 1
        phi_k = n_triangle * (PI / 3.0d0) + j_phi * sc_input % discretization % derived % dphi_k
        r_max = r_max_phi(MOD(ABS(phi_k), PI / 3))
        dr = r_max / gamma % Nk_points
        r_k = i_r * dr

        !Transform from graphene reciprocal lattice to kx and ky
        kx = r_k * COS(phi_k)
        ky = r_k * SIN(phi_k)

        DO band = 1, sc_input % discretization % SUBBANDS
          Hamiltonian_const_band = Hamiltonian_const
          CALL COMPUTE_SUBBAND_POTENTIAL(Hamiltonian_const_band, band, sc_input % physical % subband_params % Subband_energies, sc_input % discretization)

#if BASIS_MODE == SPIN_ORBITAL_BASIS
          CALL GET_LOCAL_CHARGE_AND_DELTA(Hamiltonian_const_band, &
                                          & Gamma_SC(:, :, :, band), &
                                          & Charge_dens(:, band), &
                                          & r_k, &
                                          & phi_k, &
                                          & Delta_local(:, :, :, band), &
                                          & Charge_dens_local(:, band), &
                                          & sc_input % discretization, &
                                          & sc_input % physical)
#elif BASIS_MODE == HELICAL_BASIS
          CALL GET_LOCAL_CHARGE_AND_DELTA(Hamiltonian_const_band, &
                                          & Gamma_SC(:, :, band), &
                                          & Charge_dens(:, band), &
                                          & r_k, &
                                          & phi_k, &
                                          & Delta_local(:, :, band), &
                                          & Charge_dens_local(:, band), &
                                          & sc_input % discretization, &
                                          & sc_input % physical)

#elif BASIS_MODE == TRANSFORM_BASIS
          CALL GET_LOCAL_CHARGE_AND_DELTA(Hamiltonian_const_band, &
                                          & Gamma_SC(:, :, band), &
                                          & Charge_dens(:, band), &
                                          & r_k, &
                                          & phi_k, &
                                          & Delta_local(:, :, :, band), &
                                          & Charge_dens_local(:, band), &
                                          & sc_input % discretization, &
                                          & sc_input % physical)
#endif
        END DO !band loop

        !Write result for given k point to file
        DO band = 1, sc_input % discretization % SUBBANDS
          Hamiltonian_dummy = CMPLX(0.0d0, 0.0d0, KIND=REAL64)
#if BASIS_MODE == SPIN_ORBITAL_BASIS
          CALL COMPUTE_SC(Hamiltonian_dummy, kx, ky, Gamma_SC(:, :, :, band), sc_input % discretization)
          DO i_band = 1, sc_input % discretization % derived % DIM_POSITIVE_K
            DO j_band = 1, sc_input % discretization % derived % DIM_POSITIVE_K
              file_count = File_unit_mapping(i_band, j_band, band)
              IF (k1 > 0.0d0) THEN
                WRITE (file_count, '(2E15.5, *(2E15.5))') kx, ky, &
                  & REAL(Hamiltonian_dummy(i_band, sc_input % discretization % derived % DIM_POSITIVE_K + j_band)) / meV2au, &
                  & AIMAG(Hamiltonian_dummy(i_band, sc_input % discretization % derived % DIM_POSITIVE_K + j_band)) / meV2au, &
                  & (REAL(Delta_local(neigh, i_band, j_band, band)) / meV2au / r_k, &
                  & AIMAG(Delta_local(neigh, i_band, j_band, band)) / meV2au / r_k, &
                  & neigh=0, &
                  & N_NEXT_NEIGHBOURS + N_NEAREST_NEIGHBOURS)
              ELSE
                ! At k=0, Delta_local is zero, so write zeros
                WRITE (file_count, '(2E15.5, *(2E15.5))') kx, ky, &
                  & REAL(Hamiltonian_dummy(i_band, sc_input % discretization % derived % DIM_POSITIVE_K + j_band)) / meV2au, &
                  & AIMAG(Hamiltonian_dummy(i_band, sc_input % discretization % derived % DIM_POSITIVE_K + j_band)) / meV2au, &
                  & (0.0d0, 0.0d0, neigh=0, N_NEXT_NEIGHBOURS + N_NEAREST_NEIGHBOURS)
              END IF
            END DO
          END DO
#elif BASIS_MODE == HELICAL_BASIS
          CALL GET_GAMMA_K_ORIG_BASIS(Gamma_K_orig_basis, Gamma_SC(:, :, band), U_electron, U_hole, &
                                    & Hamiltonian_const_band, kx, ky, &
                                    & sc_input % physical, sc_input % discretization)

          DO i_band = 1, sc_input % discretization % derived % DIM_POSITIVE_K
            DO j_band = 1, sc_input % discretization % derived % DIM_POSITIVE_K
              file_count = File_unit_mapping(i_band, j_band, band)
              IF (k1 > 0.0d0) THEN
                WRITE (file_count, '(2E15.5, *(2E15.5))') kx, ky, &
                  & REAL(Gamma_K_orig_basis(i_band, j_band)) / meV2au, &
                  & AIMAG(Gamma_K_orig_basis(i_band, j_band)) / meV2au, &
                  & (REAL(Delta_local(i_band, j_band, band)) / meV2au / r_k, &
                  & AIMAG(Delta_local(i_band, j_band, band)) / meV2au / r_k, &
                  & neigh=0, &
                  & N_NEXT_NEIGHBOURS + N_NEAREST_NEIGHBOURS) !! Repeating values to unify format between bases.
              ELSE
                ! At k=0, Delta_local is zero, so write zeros
                WRITE (file_count, '(2E15.5, *(2E15.5))') kx, ky, &
                  & REAL(Gamma_K_orig_basis(i_band, j_band)) / meV2au, &
                  & AIMAG(Gamma_K_orig_basis(i_band, j_band)) / meV2au, &
                  & (0.0d0, 0.0d0, neigh=0, N_NEXT_NEIGHBOURS + N_NEAREST_NEIGHBOURS)
              END IF
            END DO
          END DO
#elif BASIS_MODE == TRANSFORM_BASIS
          CALL GET_GAMMA_K_ORIG_BASIS(Gamma_K_orig_basis, Gamma_SC(:, :, band), U_electron, U_hole, &
                                    & Hamiltonian_const_band, kx, ky, &
                                    & sc_input % physical, sc_input % discretization)

          DO i_band = 1, sc_input % discretization % derived % DIM_POSITIVE_K
            DO j_band = 1, sc_input % discretization % derived % DIM_POSITIVE_K
              file_count = File_unit_mapping(i_band, j_band, band)
              IF (k1 > 0.0d0) THEN
                WRITE (file_count, '(2E15.5, *(2E15.5))') kx, ky, &
                  & REAL(Gamma_K_orig_basis(i_band, j_band)) / meV2au, &
                  & AIMAG(Gamma_K_orig_basis(i_band, j_band)) / meV2au, &
                  & (REAL(Delta_local(neigh, i_band, j_band, band)) / meV2au / r_k, &
                  & AIMAG(Delta_local(neigh, i_band, j_band, band)) / meV2au / r_k, &
                  & neigh=0, &
                  & N_ALL_NEIGHBOURS_UNIT_CELL) !! Repeating values to unify format between bases.
              ELSE
                ! At k=0, Delta_local is zero, so write zeros
                WRITE (file_count, '(2E15.5, *(2E15.5))') kx, ky, &
                  & REAL(Gamma_K_orig_basis(i_band, j_band)) / meV2au, &
                  & AIMAG(Gamma_K_orig_basis(i_band, j_band)) / meV2au, &
                  & (0.0d0, 0.0d0, neigh=0, N_ALL_NEIGHBOURS_UNIT_CELL)
              END IF
            END DO
          END DO
#endif

        END DO ! band loop
      END DO ! r_k loop
    END DO ! j_phi loop
  END DO ! n_triangle
  !$omp end do
  !$omp end parallel

  CLOSE (file_count)

  !Close all files
  DO i_band = 1, sc_input % discretization % derived % DIM_POSITIVE_K
    DO j_band = 1, sc_input % discretization % derived % DIM_POSITIVE_K
      DO band = 1, sc_input % discretization % SUBBANDS
        file_count = File_unit_mapping(i_band, j_band, band)
        CLOSE (file_count)
      END DO
    END DO
  END DO

  IF (ALLOCATED(sc_input % physical % subband_params % V_layer)) DEALLOCATE (sc_input % physical % subband_params % V_layer)
  IF (ALLOCATED(sc_input % physical % subband_params % Subband_energies)) DEALLOCATE (sc_input % physical % subband_params % Subband_energies) !Deallocate global variable

  DEALLOCATE (Hamiltonian_const)
  DEALLOCATE (Hamiltonian_const_band)
  DEALLOCATE (Hamiltonian_dummy)
  DEALLOCATE (Gamma_SC)
  DEALLOCATE (Charge_dens)
  DEALLOCATE (Delta_local)
  DEALLOCATE (Charge_dens_local)
  DEALLOCATE (U_electron)
  DEALLOCATE (U_hole)
  DEALLOCATE (File_unit_mapping)
END SUBROUTINE CALCULATE_GAMMA_K

SUBROUTINE TRANSFORM_GAMMA_TO_REAL_SPACE(transformation)
  USE writers
  !! This subroutine reads Gamma in the band basis,
  !! calculates the shape of Gamma(k) in the spin-orbital-sublattice basis,
  !! and performs a Fourier transform to get Gamma(\delta_i).
  !! \delta_i is the vector to i-th neighbour.
  TYPE(post_transformation_t), INTENT(IN) :: transformation
  TYPE(sc_input_params_t) :: sc_input

  COMPLEX(REAL64), ALLOCATABLE :: Gamma_SC(:, :, :) !! Supercondicting pairings read from a simulation (band basis)
  REAL(REAL64), ALLOCATABLE :: Charge_dens(:, :) !! Charge density read from a simulation (band basis)
  REAL(REAL64), ALLOCATABLE :: Charge_dens_spin_orbital(:, :) !! Charge density read from a simulation (band basis)

  COMPLEX(REAL64), ALLOCATABLE :: Gamma_real_space(:, :, :, :) !! Gamma in the real space (spin-orbital basis)

  COMPLEX(REAL64), ALLOCATABLE :: Hamiltonian_const(:, :) !! k-indepndent and band-independent part of the Hamiltonian
  COMPLEX(REAL64), ALLOCATABLE :: Hamiltonian_const_band(:, :) !! k-independent, band-dependent Hamiltonian

  INTEGER(INT32), ALLOCATABLE :: File_unit_mapping(:, :, :)

  INTEGER(INT32) :: n_triangle, j_phi, i_r
  REAL(REAL64) :: phi_k, r_k, r_max, dr, phi_k_min
  REAL(REAL64) :: kx, ky
  INTEGER(INT32) :: band
  CHARACTER(LEN=200) filename
  INTEGER(INT32) :: file_count

  CALL GET_INPUT(TRIM(transformation % path)//"input.nml", sc_input)
  !Redefining step in radial and angular directions according to postprocessing parameters
  sc_input % discretization % k1_steps = transformation % Nr_points
  sc_input % discretization % k2_steps = transformation % Nphi_points

  sc_input % discretization % derived % dr_k = R_K_MAX / transformation % Nr_points
  sc_input % discretization % derived % dphi_k = (PI / 3.0d0) / transformation % Nphi_points  !Slicing every hexagon's triangle into the same number of phi steps

  ASSOCIATE (DIM_POSITIVE_K => sc_input % discretization % derived % DIM_POSITIVE_K, &
           & DIM => sc_input % discretization % derived % DIM, &
           & SUBBANDS => sc_input % discretization % SUBBANDS)
    ALLOCATE (Gamma_SC(DIM_POSITIVE_K, DIM_POSITIVE_K, SUBBANDS))
    ALLOCATE (Charge_dens(DIM_POSITIVE_K, SUBBANDS))
    ALLOCATE (Charge_dens_spin_orbital(DIM_POSITIVE_K, SUBBANDS))
    ALLOCATE (Gamma_real_space(0:(N_ALL_NEIGHBOURS_UNIT_CELL), DIM_POSITIVE_K, DIM_POSITIVE_K, SUBBANDS))
    ALLOCATE (Hamiltonian_const(DIM, DIM))
    ALLOCATE (Hamiltonian_const_band(DIM, DIM))
    ALLOCATE (File_unit_mapping(DIM_POSITIVE_K, DIM_POSITIVE_K, SUBBANDS))
  END ASSOCIATE

  Gamma_SC = CMPLX(0.0d0, 0.0d0, KIND=REAL64)
  Charge_dens = 0.0d0
  Gamma_real_space = CMPLX(0.0d0, 0.0d0, KIND=REAL64)
  Hamiltonian_const = CMPLX(0.0d0, 0.0d0, KIND=REAL64)
  Hamiltonian_const_band = CMPLX(0.0d0, 0.0d0, KIND=REAL64)

  CALL GET_SAFE_GAMMA_SC(Gamma_SC, transformation % path, sc_input % discretization)
  CALL GET_SAFE_CHARGE_DENS(Charge_dens, transformation % path, sc_input % discretization)

  CALL COMPUTE_K_INDEPENDENT_TERMS(Hamiltonian_const, sc_input % discretization, sc_input % physical)

  DO band = 1, sc_input % discretization % SUBBANDS
    Hamiltonian_const_band = Hamiltonian_const
    CALL COMPUTE_SUBBAND_POTENTIAL(Hamiltonian_const_band, band, sc_input % physical % subband_params % Subband_energies, sc_input % discretization)

    CALL ROMBERG_INTEGRATE_OVER_CHUNKS(Hamiltonian_const_band, Gamma_SC(:, :, band), Charge_dens(:, band), &
                                      & Gamma_real_space(:, :, :, band), Charge_dens_spin_orbital(:, band), sc_input)

  END DO

  Gamma_real_space = Gamma_real_space / JACOBIAN

  CALL PRINT_GAMMA(Gamma_real_space, "Gamma_real_space_transformed", sc_input % discretization)

  DEALLOCATE (Gamma_SC)
  DEALLOCATE (Charge_dens)
  DEALLOCATE (Gamma_real_space)
  DEALLOCATE (Hamiltonian_const)
  DEALLOCATE (Hamiltonian_const_band)
  DEALLOCATE (File_unit_mapping)

END SUBROUTINE TRANSFORM_GAMMA_TO_REAL_SPACE

END MODULE symmetry
