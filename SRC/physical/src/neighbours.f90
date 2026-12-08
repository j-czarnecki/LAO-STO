MODULE neighbours
use, intrinsic :: iso_fortran_env, only: real64, int8, int16, int32, int64
IMPLICIT NONE
SAVE

INTEGER(INT32), PARAMETER :: N_NEIGHBOURS = 3
INTEGER(INT32), PARAMETER :: N_NEAREST_NEIGHBOURS = 6 !! Number of nearest neighbours in elementary cell
INTEGER(INT32), PARAMETER :: N_NEXT_NEIGHBOURS = 6

INTEGER(INT32), PARAMETER :: N_ALL_NEIGHBOURS = N_NEIGHBOURS + N_NEXT_NEIGHBOURS

!Constants for hexagonal lattice and looping
! The code below is auto-generated using Lattice/neighbours_generator.py (NeighboursGenerator.generateFortran)
#ifndef LONG_RANGE_PAIRING
INTEGER(INT32), PRIVATE :: I
INTEGER(INT32), PARAMETER :: N_ALL_NEIGHBOURS_UNIT_CELL = 12
INTEGER(INT32), PARAMETER :: N_INTRALAT_PAIRINGS = 6
INTEGER(INT32), PARAMETER :: N_INTERLAT_PAIRINGS = 6

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTRALAT_DATA_1(7) = [ &
                             0, &
                             7, &
                             8, &
                             9, &
                             10, &
                             11, &
                             12]

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTRALAT(0:N_INTRALAT_PAIRINGS) = [ &
                             (GAMMA_INDEXING_INTRALAT_DATA_1(I), I=1,7)]

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTERLAT_FORWARD_DATA_1(3) = [ &
                             1, &
                             2, &
                             3]

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTERLAT_FORWARD(N_INTERLAT_PAIRINGS / 2) = [ &
                             (GAMMA_INDEXING_INTERLAT_FORWARD_DATA_1(I), I=1,3)]

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTERLAT_BACKWARD_DATA_1(3) = [ &
                             4, &
                             5, &
                             6]

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTERLAT_BACKWARD(N_INTERLAT_PAIRINGS / 2) = [ &
                             (GAMMA_INDEXING_INTERLAT_BACKWARD_DATA_1(I), I=1,3)]

REAL(REAL64), PARAMETER :: PAIRING_VECTORS_DATA_1(26) = [ &
                             0.0d0, 0.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), -1.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), -1.0d0/2.0d0, &
                             0.0d0, 1.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), 1.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), 1.0d0/2.0d0, &
                             0.0d0, -1.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), -3.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), -3.0d0/2.0d0, &
                             sqrt(3.0d0), 0.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), 3.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), 3.0d0/2.0d0, &
                             -sqrt(3.0d0), 0.0d0]

REAL(REAL64), PARAMETER :: PAIRING_VECTORS(2, 0:N_ALL_NEIGHBOURS_UNIT_CELL) = RESHAPE([ &
                             (PAIRING_VECTORS_DATA_1(I), I=1,26)], [2, N_ALL_NEIGHBOURS_UNIT_CELL + 1])

#endif

#ifdef LONG_RANGE_PAIRING
INTEGER(INT32), PRIVATE :: I
INTEGER(INT32), PARAMETER :: N_ALL_NEIGHBOURS_UNIT_CELL = 294
INTEGER(INT32), PARAMETER :: N_INTRALAT_PAIRINGS = 90
INTEGER(INT32), PARAMETER :: N_INTERLAT_PAIRINGS = 204

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTRALAT_DATA_1(91) = [ &
                             0, &
                             7, &
                             8, &
                             9, &
                             10, &
                             11, &
                             12, &
                             31, &
                             32, &
                             33, &
                             34, &
                             35, &
                             36, &
                             37, &
                             38, &
                             39, &
                             40, &
                             41, &
                             42, &
                             73, &
                             74, &
                             75, &
                             76, &
                             77, &
                             78, &
                             79, &
                             80, &
                             81, &
                             82, &
                             83, &
                             84, &
                             91, &
                             92, &
                             93, &
                             94, &
                             95, &
                             96, &
                             121, &
                             122, &
                             123, &
                             124, &
                             125, &
                             126, &
                             139, &
                             140, &
                             141, &
                             142, &
                             143, &
                             144, &
                             145, &
                             146, &
                             147, &
                             148, &
                             149, &
                             150, &
                             163, &
                             164, &
                             165, &
                             166, &
                             167, &
                             168, &
                             199, &
                             200, &
                             201, &
                             202, &
                             203, &
                             204, &
                             205, &
                             206, &
                             207, &
                             208, &
                             209, &
                             210, &
                             223, &
                             224, &
                             225, &
                             226, &
                             227, &
                             228, &
                             229, &
                             230, &
                             231, &
                             232, &
                             233, &
                             234, &
                             265, &
                             266, &
                             267, &
                             268, &
                             269, &
                             270]

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTRALAT(0:N_INTRALAT_PAIRINGS) = [ &
                             (GAMMA_INDEXING_INTRALAT_DATA_1(I), I=1,91)]

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTERLAT_FORWARD_DATA_1(100) = [ &
                             1, &
                             2, &
                             3, &
                             13, &
                             14, &
                             15, &
                             19, &
                             20, &
                             21, &
                             22, &
                             23, &
                             24, &
                             43, &
                             44, &
                             45, &
                             46, &
                             47, &
                             48, &
                             55, &
                             56, &
                             57, &
                             61, &
                             62, &
                             63, &
                             64, &
                             65, &
                             66, &
                             85, &
                             86, &
                             87, &
                             97, &
                             98, &
                             99, &
                             100, &
                             101, &
                             102, &
                             109, &
                             110, &
                             111, &
                             112, &
                             113, &
                             114, &
                             127, &
                             128, &
                             129, &
                             130, &
                             131, &
                             132, &
                             151, &
                             152, &
                             153, &
                             154, &
                             155, &
                             156, &
                             169, &
                             170, &
                             171, &
                             172, &
                             173, &
                             174, &
                             175, &
                             176, &
                             177, &
                             187, &
                             188, &
                             189, &
                             190, &
                             191, &
                             192, &
                             211, &
                             212, &
                             213, &
                             214, &
                             215, &
                             216, &
                             235, &
                             236, &
                             237, &
                             241, &
                             242, &
                             243, &
                             244, &
                             245, &
                             246, &
                             253, &
                             254, &
                             255, &
                             256, &
                             257, &
                             258, &
                             271, &
                             272, &
                             273, &
                             274, &
                             275, &
                             276, &
                             283, &
                             284, &
                             285, &
                             286]

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTERLAT_FORWARD_DATA_2(2) = [ &
                             287, &
                             288]

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTERLAT_FORWARD(N_INTERLAT_PAIRINGS / 2) = [ &
                             (GAMMA_INDEXING_INTERLAT_FORWARD_DATA_1(I), I=1,100), &
                             (GAMMA_INDEXING_INTERLAT_FORWARD_DATA_2(I), I=1,2)]

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTERLAT_BACKWARD_DATA_1(100) = [ &
                             4, &
                             5, &
                             6, &
                             16, &
                             17, &
                             18, &
                             25, &
                             26, &
                             27, &
                             28, &
                             29, &
                             30, &
                             49, &
                             50, &
                             51, &
                             52, &
                             53, &
                             54, &
                             58, &
                             59, &
                             60, &
                             67, &
                             68, &
                             69, &
                             70, &
                             71, &
                             72, &
                             88, &
                             89, &
                             90, &
                             103, &
                             104, &
                             105, &
                             106, &
                             107, &
                             108, &
                             115, &
                             116, &
                             117, &
                             118, &
                             119, &
                             120, &
                             133, &
                             134, &
                             135, &
                             136, &
                             137, &
                             138, &
                             157, &
                             158, &
                             159, &
                             160, &
                             161, &
                             162, &
                             178, &
                             179, &
                             180, &
                             181, &
                             182, &
                             183, &
                             184, &
                             185, &
                             186, &
                             193, &
                             194, &
                             195, &
                             196, &
                             197, &
                             198, &
                             217, &
                             218, &
                             219, &
                             220, &
                             221, &
                             222, &
                             238, &
                             239, &
                             240, &
                             247, &
                             248, &
                             249, &
                             250, &
                             251, &
                             252, &
                             259, &
                             260, &
                             261, &
                             262, &
                             263, &
                             264, &
                             277, &
                             278, &
                             279, &
                             280, &
                             281, &
                             282, &
                             289, &
                             290, &
                             291, &
                             292]

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTERLAT_BACKWARD_DATA_2(2) = [ &
                             293, &
                             294]

INTEGER(INT32), PARAMETER :: GAMMA_INDEXING_INTERLAT_BACKWARD(N_INTERLAT_PAIRINGS / 2) = [ &
                             (GAMMA_INDEXING_INTERLAT_BACKWARD_DATA_1(I), I=1,100), &
                             (GAMMA_INDEXING_INTERLAT_BACKWARD_DATA_2(I), I=1,2)]

REAL(REAL64), PARAMETER :: PAIRING_VECTORS_DATA_1(200) = [ &
                             0.0d0, 0.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), -1.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), -1.0d0/2.0d0, &
                             0.0d0, 1.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), 1.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), 1.0d0/2.0d0, &
                             0.0d0, -1.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), -3.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), -3.0d0/2.0d0, &
                             sqrt(3.0d0), 0.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), 3.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), 3.0d0/2.0d0, &
                             -sqrt(3.0d0), 0.0d0, &
                             0.0d0, -2.0d0, &
                             sqrt(3.0d0), 1.0d0, &
                             -sqrt(3.0d0), 1.0d0, &
                             0.0d0, 2.0d0, &
                             -sqrt(3.0d0), -1.0d0, &
                             sqrt(3.0d0), -1.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), -1.0d0/2.0d0, &
                             -sqrt(3.0d0), -2.0d0, &
                             sqrt(3.0d0), -2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), -1.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), 5.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), 5.0d0/2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), 1.0d0/2.0d0, &
                             sqrt(3.0d0), 2.0d0, &
                             -sqrt(3.0d0), 2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), 1.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), -5.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), -5.0d0/2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), -3.0d0/2.0d0, &
                             0.0d0, -3.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), -3.0d0/2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), 3.0d0/2.0d0, &
                             0.0d0, 3.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), 3.0d0/2.0d0, &
                             -sqrt(3.0d0), -3.0d0, &
                             sqrt(3.0d0), -3.0d0, &
                             2*sqrt(3.0d0), 0.0d0, &
                             sqrt(3.0d0), 3.0d0, &
                             -sqrt(3.0d0), 3.0d0, &
                             -2*sqrt(3.0d0), 0.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), -7.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), -7.0d0/2.0d0, &
                             2*sqrt(3.0d0), 1.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), 5.0d0/2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), 5.0d0/2.0d0, &
                             -2*sqrt(3.0d0), 1.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), 7.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), 7.0d0/2.0d0, &
                             -2*sqrt(3.0d0), -1.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), -5.0d0/2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), -5.0d0/2.0d0, &
                             2*sqrt(3.0d0), -1.0d0, &
                             -2*sqrt(3.0d0), -2.0d0, &
                             2*sqrt(3.0d0), -2.0d0, &
                             0.0d0, 4.0d0, &
                             2*sqrt(3.0d0), 2.0d0, &
                             -2*sqrt(3.0d0), 2.0d0, &
                             0.0d0, -4.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), -1.0d0/2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), -7.0d0/2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), -7.0d0/2.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), -1.0d0/2.0d0, &
                             sqrt(3.0d0), 4.0d0, &
                             -sqrt(3.0d0), 4.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), 1.0d0/2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), 7.0d0/2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), 7.0d0/2.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), 1.0d0/2.0d0, &
                             -sqrt(3.0d0), -4.0d0, &
                             sqrt(3.0d0), -4.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), -3.0d0/2.0d0, &
                             -2*sqrt(3.0d0), -3.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), -9.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), -9.0d0/2.0d0, &
                             2*sqrt(3.0d0), -3.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), -3.0d0/2.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), 3.0d0/2.0d0, &
                             2*sqrt(3.0d0), 3.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), 9.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), 9.0d0/2.0d0, &
                             -2*sqrt(3.0d0), 3.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), 3.0d0/2.0d0, &
                             0.0d0, -5.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), 5.0d0/2.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), 5.0d0/2.0d0, &
                             0.0d0, 5.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), -5.0d0/2.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), -5.0d0/2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), -9.0d0/2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), -9.0d0/2.0d0, &
                             3*sqrt(3.0d0), 0.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), 9.0d0/2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), 9.0d0/2.0d0, &
                             -3*sqrt(3.0d0), 0.0d0, &
                             -sqrt(3.0d0), -5.0d0, &
                             sqrt(3.0d0), -5.0d0, &
                             3*sqrt(3.0d0), 1.0d0]

REAL(REAL64), PARAMETER :: PAIRING_VECTORS_DATA_2(200) = [ &
                             2*sqrt(3.0d0), 4.0d0, &
                             -2*sqrt(3.0d0), 4.0d0, &
                             -3*sqrt(3.0d0), 1.0d0, &
                             sqrt(3.0d0), 5.0d0, &
                             -sqrt(3.0d0), 5.0d0, &
                             -3*sqrt(3.0d0), -1.0d0, &
                             -2*sqrt(3.0d0), -4.0d0, &
                             2*sqrt(3.0d0), -4.0d0, &
                             3*sqrt(3.0d0), -1.0d0, &
                             -3*sqrt(3.0d0), -2.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), -7.0d0/2.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), -7.0d0/2.0d0, &
                             3*sqrt(3.0d0), -2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), 11.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), 11.0d0/2.0d0, &
                             3*sqrt(3.0d0), 2.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), 7.0d0/2.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), 7.0d0/2.0d0, &
                             -3*sqrt(3.0d0), 2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), -11.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), -11.0d0/2.0d0, &
                             -3*sqrt(3.0d0), -3.0d0, &
                             0.0d0, -6.0d0, &
                             3*sqrt(3.0d0), -3.0d0, &
                             3*sqrt(3.0d0), 3.0d0, &
                             0.0d0, 6.0d0, &
                             -3*sqrt(3.0d0), 3.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), -1.0d0/2.0d0, &
                             -2*sqrt(3.0d0), -5.0d0, &
                             2*sqrt(3.0d0), -5.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), -1.0d0/2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), 11.0d0/2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), 11.0d0/2.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), 1.0d0/2.0d0, &
                             2*sqrt(3.0d0), 5.0d0, &
                             -2*sqrt(3.0d0), 5.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), 1.0d0/2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), -11.0d0/2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), -11.0d0/2.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), -3.0d0/2.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), -9.0d0/2.0d0, &
                             -sqrt(3.0d0), -6.0d0, &
                             sqrt(3.0d0), -6.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), -9.0d0/2.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), -3.0d0/2.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), 3.0d0/2.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), 9.0d0/2.0d0, &
                             sqrt(3.0d0), 6.0d0, &
                             -sqrt(3.0d0), 6.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), 9.0d0/2.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), 3.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), -13.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), -13.0d0/2.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), 5.0d0/2.0d0, &
                             3*sqrt(3.0d0), 4.0d0, &
                             -3*sqrt(3.0d0), 4.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), 5.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), 13.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), 13.0d0/2.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), -5.0d0/2.0d0, &
                             -3*sqrt(3.0d0), -4.0d0, &
                             3*sqrt(3.0d0), -4.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), -5.0d0/2.0d0, &
                             -2*sqrt(3.0d0), -6.0d0, &
                             2*sqrt(3.0d0), -6.0d0, &
                             4*sqrt(3.0d0), 0.0d0, &
                             2*sqrt(3.0d0), 6.0d0, &
                             -2*sqrt(3.0d0), 6.0d0, &
                             -4*sqrt(3.0d0), 0.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), -7.0d0/2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), -13.0d0/2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), -13.0d0/2.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), -7.0d0/2.0d0, &
                             4*sqrt(3.0d0), 1.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), 11.0d0/2.0d0, &
                             0.0d0, 7.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), 11.0d0/2.0d0, &
                             -4*sqrt(3.0d0), 1.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), 7.0d0/2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), 13.0d0/2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), 13.0d0/2.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), 7.0d0/2.0d0, &
                             -4*sqrt(3.0d0), -1.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), -11.0d0/2.0d0, &
                             0.0d0, -7.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), -11.0d0/2.0d0, &
                             4*sqrt(3.0d0), -1.0d0, &
                             -4*sqrt(3.0d0), -2.0d0, &
                             -3*sqrt(3.0d0), -5.0d0, &
                             3*sqrt(3.0d0), -5.0d0, &
                             4*sqrt(3.0d0), -2.0d0, &
                             sqrt(3.0d0), 7.0d0, &
                             -sqrt(3.0d0), 7.0d0, &
                             4*sqrt(3.0d0), 2.0d0, &
                             3*sqrt(3.0d0), 5.0d0, &
                             -3*sqrt(3.0d0), 5.0d0, &
                             -4*sqrt(3.0d0), 2.0d0, &
                             -sqrt(3.0d0), -7.0d0, &
                             sqrt(3.0d0), -7.0d0, &
                             -4*sqrt(3.0d0), -3.0d0]

REAL(REAL64), PARAMETER :: PAIRING_VECTORS_DATA_3(190) = [ &
                             -7.0d0/2.0d0*sqrt(3.0d0), -9.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), -15.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), -15.0d0/2.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), -9.0d0/2.0d0, &
                             4*sqrt(3.0d0), -3.0d0, &
                             4*sqrt(3.0d0), 3.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), 9.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), 15.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), 15.0d0/2.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), 9.0d0/2.0d0, &
                             -4*sqrt(3.0d0), 3.0d0, &
                             -9.0d0/2.0d0*sqrt(3.0d0), -1.0d0/2.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), -13.0d0/2.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), -13.0d0/2.0d0, &
                             (9.0d0/2.0d0)*sqrt(3.0d0), -1.0d0/2.0d0, &
                             2*sqrt(3.0d0), 7.0d0, &
                             -2*sqrt(3.0d0), 7.0d0, &
                             (9.0d0/2.0d0)*sqrt(3.0d0), 1.0d0/2.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), 13.0d0/2.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), 13.0d0/2.0d0, &
                             -9.0d0/2.0d0*sqrt(3.0d0), 1.0d0/2.0d0, &
                             -2*sqrt(3.0d0), -7.0d0, &
                             2*sqrt(3.0d0), -7.0d0, &
                             -9.0d0/2.0d0*sqrt(3.0d0), -3.0d0/2.0d0, &
                             -3*sqrt(3.0d0), -6.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), -15.0d0/2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), -15.0d0/2.0d0, &
                             3*sqrt(3.0d0), -6.0d0, &
                             (9.0d0/2.0d0)*sqrt(3.0d0), -3.0d0/2.0d0, &
                             (9.0d0/2.0d0)*sqrt(3.0d0), 3.0d0/2.0d0, &
                             3*sqrt(3.0d0), 6.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), 15.0d0/2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), 15.0d0/2.0d0, &
                             -3*sqrt(3.0d0), 6.0d0, &
                             -9.0d0/2.0d0*sqrt(3.0d0), 3.0d0/2.0d0, &
                             0.0d0, -8.0d0, &
                             4*sqrt(3.0d0), 4.0d0, &
                             -4*sqrt(3.0d0), 4.0d0, &
                             0.0d0, 8.0d0, &
                             -4*sqrt(3.0d0), -4.0d0, &
                             4*sqrt(3.0d0), -4.0d0, &
                             -sqrt(3.0d0), -8.0d0, &
                             sqrt(3.0d0), -8.0d0, &
                             (9.0d0/2.0d0)*sqrt(3.0d0), 5.0d0/2.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), 11.0d0/2.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), 11.0d0/2.0d0, &
                             -9.0d0/2.0d0*sqrt(3.0d0), 5.0d0/2.0d0, &
                             sqrt(3.0d0), 8.0d0, &
                             -sqrt(3.0d0), 8.0d0, &
                             -9.0d0/2.0d0*sqrt(3.0d0), -5.0d0/2.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), -11.0d0/2.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), -11.0d0/2.0d0, &
                             (9.0d0/2.0d0)*sqrt(3.0d0), -5.0d0/2.0d0, &
                             -9.0d0/2.0d0*sqrt(3.0d0), -7.0d0/2.0d0, &
                             -4*sqrt(3.0d0), -5.0d0, &
                             4*sqrt(3.0d0), -5.0d0, &
                             (9.0d0/2.0d0)*sqrt(3.0d0), -7.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), 17.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), 17.0d0/2.0d0, &
                             (9.0d0/2.0d0)*sqrt(3.0d0), 7.0d0/2.0d0, &
                             4*sqrt(3.0d0), 5.0d0, &
                             -4*sqrt(3.0d0), 5.0d0, &
                             -9.0d0/2.0d0*sqrt(3.0d0), 7.0d0/2.0d0, &
                             -1.0d0/2.0d0*sqrt(3.0d0), -17.0d0/2.0d0, &
                             (1.0d0/2.0d0)*sqrt(3.0d0), -17.0d0/2.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), -15.0d0/2.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), -15.0d0/2.0d0, &
                             5*sqrt(3.0d0), 0.0d0, &
                             (5.0d0/2.0d0)*sqrt(3.0d0), 15.0d0/2.0d0, &
                             -5.0d0/2.0d0*sqrt(3.0d0), 15.0d0/2.0d0, &
                             -5*sqrt(3.0d0), 0.0d0, &
                             -2*sqrt(3.0d0), -8.0d0, &
                             2*sqrt(3.0d0), -8.0d0, &
                             5*sqrt(3.0d0), 1.0d0, &
                             3*sqrt(3.0d0), 7.0d0, &
                             -3*sqrt(3.0d0), 7.0d0, &
                             -5*sqrt(3.0d0), 1.0d0, &
                             2*sqrt(3.0d0), 8.0d0, &
                             -2*sqrt(3.0d0), 8.0d0, &
                             -5*sqrt(3.0d0), -1.0d0, &
                             -3*sqrt(3.0d0), -7.0d0, &
                             3*sqrt(3.0d0), -7.0d0, &
                             5*sqrt(3.0d0), -1.0d0, &
                             -5*sqrt(3.0d0), -2.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), -13.0d0/2.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), -13.0d0/2.0d0, &
                             5*sqrt(3.0d0), -2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), 17.0d0/2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), 17.0d0/2.0d0, &
                             5*sqrt(3.0d0), 2.0d0, &
                             (7.0d0/2.0d0)*sqrt(3.0d0), 13.0d0/2.0d0, &
                             -7.0d0/2.0d0*sqrt(3.0d0), 13.0d0/2.0d0, &
                             -5*sqrt(3.0d0), 2.0d0, &
                             -3.0d0/2.0d0*sqrt(3.0d0), -17.0d0/2.0d0, &
                             (3.0d0/2.0d0)*sqrt(3.0d0), -17.0d0/2.0d0]

REAL(REAL64), PARAMETER :: PAIRING_VECTORS(2, 0:N_ALL_NEIGHBOURS_UNIT_CELL) = RESHAPE([ &
                             (PAIRING_VECTORS_DATA_1(I), I=1,200), &
                             (PAIRING_VECTORS_DATA_2(I), I=1,200), &
                             (PAIRING_VECTORS_DATA_3(I), I=1,190)], [2, N_ALL_NEIGHBOURS_UNIT_CELL + 1])

#endif

CONTAINS

PURE RECURSIVE SUBROUTINE COMPUTE_NEIGHBOURS_PAIRINGS(Pairings, kx, ky)
  COMPLEX(REAL64), INTENT(OUT) :: Pairings(0:N_ALL_NEIGHBOURS_UNIT_CELL)
  REAL(REAL64), INTENT(IN) :: kx, ky

  INTEGER(INT32) :: neigh
  REAL(REAL64) :: dot_product

  Pairings = CMPLX(0.0d0, 0.0d0, KIND=REAL64)
  DO neigh = 0, N_ALL_NEIGHBOURS_UNIT_CELL
    dot_product = kx * PAIRING_VECTORS(1, neigh) + ky * PAIRING_VECTORS(2, neigh)
    Pairings(neigh) = CMPLX(COS(dot_product), SIN(dot_product), KIND=REAL64)
  END DO

END SUBROUTINE COMPUTE_NEIGHBOURS_PAIRINGS

END MODULE neighbours
