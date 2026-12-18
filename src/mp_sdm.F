!-----------------------------------------------------------------------
!
!  sdm_cm1:  the super-droplet method (SDM) with mixed-phase
!  microphysics, from SCALE-SDM 0.2.5-2.2.2 (Shima et al. 2020, Geosci.
!  Model Dev. 13, 4107-4157;  Shima et al. 2009, QJRMS 135, 1307), in
!  CM1  (ptype = 70)
!
!  Each super-droplet (SD) stands for "n" identical real particles (its
!  multiplicity) at one position:  an aerosol particle, a cloud or rain
!  drop, or an ice particle (a porous spheroid:  equatorial and polar
!  radii, density, rime mass, number of monomers, freezing temperature
!  of its insoluble ice nuclei).  There are no hydrometeor categories.
!  Processes (substeps of length sdm_dtcmph):
!    1 condensation / evaporation of drops and haze (Koehler),
!    2 collision-coalescence, riming, aggregation (Monte Carlo SDM),
!    3 motion with the wind and terminal velocity (Beard 1976 drops,
!      Boehm 1992 ice), surface precipitation,
!    4 immersion freezing (singular, Niemand 2012 INAS), homogeneous
!      freezing (-38 C), melting,
!    5 deposition / sublimation of ice with habit (Chen and Lamb 1994).
!  Vapor (qv) and theta are CM1's;  the SDs exchange water and latent
!  heat with them.  qc, qr, qi, qs, qg in q3d are diagnosed from the
!  SDs every step (CM1 uses them for condensate loading, radiation and
!  output;  CM1 also advects them, but the values are replaced):
!    qc, qr   liquid SDs with radius below / above sdm_rqc2qr
!    qg       ice SDs whose rime mass is more than 30% of their mass
!    qs       other ice SDs with more than 10 monomers
!    qi       other ice SDs
!
!  Differences from SCALE-SDM (marked "CM1:" in the code):
!  - Results do not depend on the number of processors:  random numbers
!    are counter-based (from the SD's identity, the step and the
!    purpose), not from a per-process sequence;  the SDs are kept sorted
!    by grid cell and identity, so sums are done in the same order;  the
!    initial SDs are made per grid cell, from that cell's global index.
!  - Initial SDs:  the number in each cell is the expected number
!    (sdm_inisdnc per sdm_sdnmlvol) rounded randomly, with positions
!    uniform within the cell (SCALE draws positions over the whole
!    domain).  Soluble or insoluble (ice-nucleating) SDs are chosen at
!    random with probability sdm_ratio_soluble (SCALE:  the first
!    fraction of the list).
!  - Momentum coupling:  CM1's buoyancy includes the loading of qc..qg,
!    in place of SCALE's sdm_mvexchg = 1 (droplet weight in MOMZ).
!  - Latent heating with CM1's latent heats and cp (eqtset = 1).
!  - Uniform horizontal grid (vertical stretching is allowed).  With
!    terrain the SD heights are in CM1's terrain-following coordinate
!    (sigma = zt*(z-zs)/(zt-zs);  the ground is sigma = 0):  the SDs
!    move vertically with sigma-dot = gz*(w - (1-sigma/zt)*(u dzs/dx +
!    v dzs/dy + dzs/dt)) (dzs/dt:  a moving domain over the terrain,
!    terrmove.F, so the SDs keep their heights while the coordinate
!    moves) and fall at gz*vt;  cell volumes are dx*dy*dsigma/gz.
!    sdm_zlower, sdm_zupper are values of sigma.
!  - Lateral boundaries:  periodic, or open (SDs leaving the domain are
!    removed;  no SDs flow in).
!  - The warm and cold versions use the same coalescence routine (the
!    cold one;  with sdm_cold = .false. all SDs are liquid).
!
!  Restart:  the SDs are written to cm1rst_sdm_XXXXXX.dat (all
!  processors' SDs, by process 0);  any number of processors can read it.
!
!  OpenACC:  the particle loops carry !$acc directives;  a CPU build
!  ignores them.  Code that must differ between CPU and GPU is in
!  #ifdef _OPENACC blocks.
!
!-----------------------------------------------------------------------
!
!  SCALE-SDM:  Copyright (c) 2012-2015, Team SCALE.  All rights reserved.
!
!  Redistribution and use in source and binary forms, with or without
!  modification, are permitted provided that the following conditions
!  are met:  Redistributions of source code must retain the above
!  copyright notice, this list of conditions and the following
!  disclaimer.  Redistributions in binary form must reproduce the above
!  copyright notice, this list of conditions and the following
!  disclaimer in the documentation and/or other materials provided with
!  the distribution.
!  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
!  "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
!  LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
!  A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
!  HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
!  INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
!  BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS
!  OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
!  ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR
!  TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE
!  USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
!  DAMAGE.
!
!-----------------------------------------------------------------------

  module sdm_cm1

  implicit none

  private
  public :: sdm_params_read,sdm_init,sdm_driver,sdm_terrain,sdm_dbz,sdm_restart_write,sdm_restart_read,  &
            sdm_cold,nsdm_q,sdm_rstnum

  integer, parameter :: r8 = selected_real_kind(15)
  integer, parameter :: i8 = selected_int_kind(18)

  !---------------------------------------------------------------------
  ! namelist &sdm_params
  logical  :: sdm_cold        = .true.      ! ice processes
  real(r8) :: sdm_dtcmph(5)   = (/ 0.1_r8, 0.2_r8, 0.4_r8, 0.4_r8, 0.1_r8 /)
                                            ! substeps (s):  condensation, coalescence,
                                            ! motion, melting/freezing, deposition
  real(r8) :: sdm_inisdnc     = 8.0_r8      ! initial SDs per sdm_sdnmlvol
  real(r8) :: sdm_sdnmlvol    = 1953125.0_r8 ! (m^3)
  real(r8) :: sdm_zlower      = 0.0_r8      ! SDs are made between these heights (m);
  real(r8) :: sdm_zupper      = -1.0_r8     ! SDs above sdm_zupper are removed (< 0:  model top)
  integer  :: sdm_aslset      = -1          ! aerosol:  1 (NH4)2SO4 (Derksen), -1 (NH4)2SO4
                                            ! (van Zanten), 2 NaCl, 3/-3 both, 12 NaCl only
  real(r8) :: sdm_fctr2multi  = 1.0_r8      ! factor on the soluble aerosol number
  real(r8) :: sdm_rqc2qr      = 40.0e-6_r8  ! radius dividing qc and qr (m)
  integer  :: sdm_colkrnl     = 2           ! drop collision kernel:  0 Golovin, 1 Long, 2 Hall,
                                            ! 3 hydrodynamic (efficiency 1)
  integer  :: sdm_colbrwn     = 0           ! 1:  Brownian coagulation too
  real(r8) :: sdm_n_mdust     = 1.0e6_r8    ! mineral dust (ice nuclei) number (m^-3)
  real(r8) :: sdm_mdust_dia   = 1.0e-6_r8   ! dust diameter (m)
  real(r8) :: sdm_ratio_soluble = 0.5_r8    ! fraction of the SDs that are soluble aerosol
  real(r8) :: sdm_iniasd_ratio  = 0.05_r8   ! fraction of insoluble SDs that are IN-inactive
  real(r8) :: sdm_tfmax       = -12.0_r8    ! range of freezing temperatures of dust (C)
  real(r8) :: sdm_tfmin       = -36.0_r8
  integer  :: sdm_seed        = 0           ! changes every random number (ensembles)

  namelist /sdm_params/ sdm_cold,sdm_dtcmph,sdm_inisdnc,sdm_sdnmlvol,sdm_zlower,sdm_zupper,  &
                        sdm_aslset,sdm_fctr2multi,sdm_rqc2qr,sdm_colkrnl,sdm_colbrwn, &
                        sdm_n_mdust,sdm_mdust_dia,sdm_ratio_soluble,sdm_iniasd_ratio,         &
                        sdm_tfmax,sdm_tfmin,sdm_seed

  integer, parameter :: nsdm_q = 6          ! q3d:  qv qc qr qi qs qg
  integer :: sdm_rstnum = 0                 ! > 0:  read the SDs from this restart (restart_read)

  !---------------------------------------------------------------------
  ! constants (SCALE's values)
  real(r8), parameter :: ONE_PI = 3.14159265358979_r8
  real(r8), parameter :: F_THRD = 4.0_r8/3.0_r8, O_THRD = 1.0_r8/3.0_r8, O_SIX = 1.0_r8/6.0_r8
  real(r8), parameter :: grav_mks = 9.80665_r8
  real(r8), parameter :: rhow_mks = 1000.0_r8, rhoi_mks = 916.8_r8
  real(r8), parameter :: t0 = 273.15_r8, psat0 = 610.7_r8
  real(r8), parameter :: rvap = 461.46_r8, rdry = 287.04_r8, cpdry = 1004.64_r8
  real(r8), parameter :: cpvap = 1845.60_r8, cliq = 4218.0_r8, cice = 2006.0_r8
  real(r8), parameter :: lhv0 = 2.5008e6_r8, lhs0 = 2.8342e6_r8
  real(r8), parameter :: lhv00 = lhv0-(cpvap-cliq)*t0, lhs00 = lhs0-(cpvap-cice)*t0
  real(r8), parameter :: epsva = rdry/rvap
  real(r8), parameter :: rgas = 8.3144621_r8, mass_air = 28.97_r8
  real(r8), parameter :: boltz = 1.38066e-23_r8
  real(r8), parameter :: Heat_C = 2.550e-2_r8   ! thermal conductivity (J/m/s/K)
  real(r8), parameter :: Diff_C = 2.52e-5_r8    ! diffusion constant of vapor (m^2/s)
  real(r8), parameter :: LatHet = lhv0, LatHet_S = lhs0
  real(r8), parameter :: LatGas = LatHet/rvap
  real(r8), parameter :: L_RL_K = LatHet*rhow_mks/Heat_C
  real(r8), parameter :: RLRv_D = rhow_mks*rvap/Diff_C
  real(r8), parameter :: CurveF = 3.3e-7_r8, ASL_FF = 4.3e-6_r8
  real(r8), parameter :: m2micro = 1.0e6_r8
  real(r8), parameter :: mass_amsul = 115.11_r8, mass_nacl = 58.44277_r8
  real(r8), parameter :: ion_amsul = 2.0_r8, ion_nacl = 2.0_r8
  real(r8), parameter :: rho_amsul = 1.78e6_r8, rho_nacl = 2.165e6_r8   ! g/m^3 (aerosol mass in g)
  real(r8), parameter :: var_k_coef = 1.0_r8
  ! aerosol size distributions
  real(r8), parameter :: n1_amsul_derksn = 118.e6_r8, n2_amsul_derksn = 11.e6_r8, n3_nacl_derksn = 0.1e6_r8
  real(r8), parameter :: rb1_amsul_derksn = 1.9e-8_r8, rb2_amsul_derksn = 5.6e-8_r8, rb3_nacl_derksn = 8.0e-7_r8
  real(r8), parameter :: sgm1_amsul_derksn = 3.3_r8, sgm2_amsul_derksn = 1.6_r8, sgm3_nacl_derksn = 2.2_r8
  real(r8), parameter :: rmax_amsul_derksn = 5.0e-6_r8, rmax_nacl_derksn = 5.0e-6_r8
  real(r8), parameter :: rmin_amsul_derksn = 2.0e-9_r8, rmin_nacl_derksn = 1.0e-7_r8
  real(r8), parameter :: n1_amsul_zanten = 90.e6_r8, n2_amsul_zanten = 15.e6_r8
  real(r8), parameter :: rb1_amsul_zanten = 3.0e-8_r8, rb2_amsul_zanten = 1.4e-7_r8
  real(r8), parameter :: sgm1_amsul_zanten = 1.28_r8, sgm2_amsul_zanten = 1.75_r8
  real(r8), parameter :: rmax_amsul_zanten = 5.0e-6_r8, rmin_amsul_zanten = 1.0e-8_r8
  ! ice nucleation (Niemand et al. 2012)
  real(r8), parameter :: a0_N12 = 1.0_r8, a1_N12 = 0.517_r8, a2_N12 = 8.934_r8
  ! drop terminal velocity (Beard 1976)
  real(r8), parameter :: vz_b(7) = (/ -0.318657e+1_r8, 0.9926960_r8, -0.153193e-2_r8, -0.987059e-3_r8, &
                                      -0.578878e-3_r8, 0.855176e-4_r8, -0.327815e-5_r8 /)
  real(r8), parameter :: vz_c(6) = (/ -0.500015e+1_r8, 0.523778e+1_r8, -0.204914e+1_r8, &
                                       0.47529400_r8, -0.542819e-1_r8, 0.238449e-2_r8 /)
  integer, parameter :: STAT_LIQ = 1, STAT_ICE = 10
  ! random-number purposes
  integer, parameter :: RN_CELLN = 1, RN_X = 2, RN_Y = 3, RN_Z = 4, RN_ASL = 5, RN_TYPE = 6,   &
                        RN_SPEC = 7, RN_TF = 8, RN_INIA = 9, RN_RARE = 10, RN_PERM = 11, RN_COL = 12
  integer, parameter :: maxslot = 4096      ! SDs per cell at the start (identity = cell*maxslot+slot)

  ! collision efficiencies of drops (Hall 1980 / Davis / Jonas)
  real(r8) :: ratcol(21), r0col(15), ecoll(15,21)
  real(r8) :: tb_habit(121)

  !---------------------------------------------------------------------
  ! the SDs on this process
  integer :: nsd = 0, nsdmax = 0
  integer(i8), allocatable, dimension(:) :: sd_id,sd_n,sd_nmono
  integer,     allocatable, dimension(:) :: sd_li,sd_cell
  real(r8),    allocatable, dimension(:) :: sd_x,sd_y,sd_z,sd_r,sd_vz,sd_re,sd_rp,sd_rho,sd_tf,sd_mrime
  real(r8),    allocatable, dimension(:,:) :: sd_asl      ! (nasl,nsdmax), g
  integer :: nasl = 1
  integer, parameter :: nattr_i = 5       ! id, n, nmono, li, (unused)
  integer :: nattr                        ! values per SD in the exchange buffers

  ! grid
  integer :: ncell                        ! ni*nj*(nk+1):  k = 0 holds SDs below the ground
  integer :: ioffg,joffg                  ! global index of local i = 0, j = 0
  real(r8) :: dxg,dyg,xlen,ylen,ztopg,zup
  real(r8), allocatable, dimension(:) :: zfg       ! zf(1:nk+1)
  real(r8), allocatable, dimension(:) :: dzc       ! layer depths
  ! terrain (sdm_terrain;  without terrain gz = 1, slopes 0):  at the
  ! columns 0..ni+1, 0..nj+1
  logical :: sdter = .false.
  real(r8), allocatable, dimension(:,:) :: sgz,srgz,sdzdx,sdzdy
  real(r8), allocatable, dimension(:) :: sigf      ! sigmaf(1:nk+1)
  integer :: nlook
  integer, allocatable, dimension(:) :: klook      ! height -> k (with a search)
  real(r8) :: dzlook
  logical :: perx,pery
  integer, allocatable, dimension(:) :: cstart,ccount   ! sorted SDs:  first and number per cell
  ! species
  real(r8) :: aslmw(2),aslion(2),aslrho(2)

  ! halo exchange buffers (comm_module, prepcorners)
  real, allocatable, dimension(:) :: nw1,nw2,ne1,ne2,sw1,sw2,se1,se2
  real, allocatable, dimension(:,:) :: pw1,pw2,pe1,pe2,ps1,ps2,pn1,pn2
  integer, allocatable, dimension(:) :: reqs_p

  logical :: initialized = .false.
  logical :: made = .false.               ! the SDs exist (made, or read from a restart file)

  CONTAINS

!-----------------------------------------------------------------------

  subroutine sdm_params_read
  use input, only : myid
#ifdef MPI
  use mpi
#endif
  implicit none
  integer :: ierr
  logical :: there
  if( myid.eq.0 )then
    inquire(file='namelist.input',exist=there)
    if( there )then
      open(unit=20,file='namelist.input',form='formatted',status='old',action='read')
      read(20,nml=sdm_params,iostat=ierr)
      if( ierr.gt.0 )then
        print *,'  error reading &sdm_params in namelist.input'
        call stopcm1
      endif
      close(unit=20)
    endif
  endif
#ifdef MPI
  call MPI_BCAST(sdm_cold         ,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_dtcmph       ,5,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_inisdnc      ,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_sdnmlvol     ,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_zlower       ,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_zupper       ,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_aslset       ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_fctr2multi   ,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_rqc2qr       ,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_colkrnl      ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_colbrwn      ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_n_mdust      ,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_mdust_dia    ,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_ratio_soluble,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_iniasd_ratio ,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_tfmax        ,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_tfmin        ,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(sdm_seed         ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
#endif
  if( .not.( abs(sdm_aslset).eq.1 .or. abs(sdm_aslset).eq.2 .or. abs(sdm_aslset).eq.3 .or.  &
             sdm_aslset.eq.12 ) )then
    if(myid.eq.0) print *,'  sdm_aslset must be 1, -1, 2, -2, 3, -3 or 12 '
    call stopcm1
  endif
  if( sdm_colkrnl.lt.0 .or. sdm_colkrnl.gt.3 )then
    if(myid.eq.0) print *,'  sdm_colkrnl must be 0, 1, 2 or 3 '
    call stopcm1
  endif
  if( minval(sdm_dtcmph).le.0.0 )then
    if(myid.eq.0) print *,'  sdm_dtcmph must be positive '
    call stopcm1
  endif
  end subroutine sdm_params_read

!-----------------------------------------------------------------------
!  grid, tables (first call of sdm_driver);  the SDs of a restart file

  subroutine sdm_terrain(gz,rgz,dzdx,dzdy,sigmaf)
! The terrain for the SDs (cm1.F, before each call of mp_driver;  the
! coordinate moves with a moving domain over the terrain)
  use input, only : itb,ite,jtb,jte,kb,ke,ni,nj,nk
  implicit none
  real, intent(in), dimension(itb:ite,jtb:jte) :: gz,rgz,dzdx,dzdy
  real, intent(in), dimension(kb:ke+1) :: sigmaf
  integer :: i,j,k
  if( .not. allocated(sgz) )then
    allocate( sgz(0:ni+1,0:nj+1),srgz(0:ni+1,0:nj+1),sdzdx(0:ni+1,0:nj+1),sdzdy(0:ni+1,0:nj+1) )
    allocate( sigf(nk+1) )
  endif
  do j=0,nj+1
  do i=0,ni+1
    sgz(i,j)   = gz(i,j)
    srgz(i,j)  = rgz(i,j)
    sdzdx(i,j) = dzdx(i,j)
    sdzdy(i,j) = dzdy(i,j)
  enddo
  enddo
  do k=1,nk+1
    sigf(k) = sigmaf(k)
  enddo
  sdter = .true.
  end subroutine sdm_terrain

!-----------------------------------------------------------------------

  subroutine sdm_init(zf)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,nx,ny,dx,dy,myi1,myj1,myid,  &
                    wbc,ebc,sbc,nbc,terrain_flag,stretch_x,stretch_y,kmt,imp,jmp,kmp,rmp
  implicit none
  real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
  integer :: k,n

  if( terrain_flag .and. .not. sdter )then
    if(myid.eq.0) print *,'  SDM:  sdm_terrain was not called '
    call stopcm1
  endif
  if( .not. allocated(sgz) )then
    allocate( sgz(0:ni+1,0:nj+1),srgz(0:ni+1,0:nj+1),sdzdx(0:ni+1,0:nj+1),sdzdy(0:ni+1,0:nj+1) )
    sgz = 1.0_r8 ; srgz = 1.0_r8 ; sdzdx = 0.0_r8 ; sdzdy = 0.0_r8
  endif
  if( stretch_x.ne.0 .or. stretch_y.ne.0 )then
    if(myid.eq.0) print *,'  ptype = 70 (SDM) needs a uniform horizontal grid (stretch_x = stretch_y = 0) '
    call stopcm1
  endif

  call sdm_tables

  dxg = dx
  dyg = dy
  xlen = dxg*nx
  ylen = dyg*ny
  ioffg = myi1-1
  joffg = myj1-1
  perx = ( wbc.eq.1 .and. ebc.eq.1 )
  pery = ( sbc.eq.1 .and. nbc.eq.1 )
  allocate( zfg(nk+1) , dzc(nk) )
  do k=1,nk+1
    if( sdter )then
      zfg(k) = sigf(k)
    else
      zfg(k) = zf(1,1,k)
    endif
  enddo
  do k=1,nk
    dzc(k) = zfg(k+1)-zfg(k)
  enddo
  ztopg = zfg(nk+1)
  zup = sdm_zupper
  if( zup.le.0.0_r8 .or. zup.gt.ztopg ) zup = ztopg
  ! height -> k:  table on a fine uniform grid, then a short search
  dzlook = 0.25_r8*minval(dzc)
  nlook = int(ztopg/dzlook)+2
  allocate( klook(0:nlook) )
  k = 1
  do n=0,nlook
    do while( k.lt.nk .and. zfg(k+1).le.n*dzlook )
      k = k+1
    enddo
    klook(n) = k
  enddo

  ncell = ni*nj*(nk+1)
  allocate( cstart(ncell+1) , ccount(ncell+1) )

  ! aerosol species
  aslmw = 1.0_r8 ; aslion = 0.0_r8 ; aslrho = 1.0_r8
  if( abs(sdm_aslset).eq.1 )then
    nasl = 1
    aslmw(1) = mass_amsul ; aslion(1) = ion_amsul ; aslrho(1) = rho_amsul
  elseif( abs(sdm_aslset).eq.2 )then
    nasl = 1
    aslmw(1) = mass_nacl ; aslion(1) = ion_nacl ; aslrho(1) = rho_nacl
  else
    nasl = 2
    aslmw(1) = mass_amsul ; aslion(1) = ion_amsul ; aslrho(1) = rho_amsul
    aslmw(2) = mass_nacl  ; aslion(2) = ion_nacl  ; aslrho(2) = rho_nacl
  endif
  ! exchange buffer:  id, n, nmono, li, x, y, z, r, re, rp, rho, tf, mrime, vz, asl(nasl)
  nattr = 14 + nasl

  allocate( nw1(kmt),nw2(kmt),ne1(kmt),ne2(kmt),sw1(kmt),sw2(kmt),se1(kmt),se2(kmt) )
  allocate( pw1(jmp,kmp),pw2(jmp,kmp),pe1(jmp,kmp),pe2(jmp,kmp) )
  allocate( ps1(imp,kmp),ps2(imp,kmp),pn1(imp,kmp),pn2(imp,kmp) )
  allocate( reqs_p(rmp) )

  call sd_alloc(1024)
  initialized = .true.

  if( sdm_rstnum.gt.0 )then
    call sdm_restart_read(sdm_rstnum)
    made = .true.
  endif

  end subroutine sdm_init

!-----------------------------------------------------------------------
!  (re)allocate the SD arrays, keeping the first nsd SDs

  subroutine sd_alloc(nnew)
  implicit none
  integer, intent(in) :: nnew
  integer(i8), allocatable, dimension(:) :: ti8
  integer,     allocatable, dimension(:) :: ti4
  real(r8),    allocatable, dimension(:) :: tr8
  real(r8),    allocatable, dimension(:,:) :: tr82
  integer :: m

  m = max(nnew,1024)
  if( m.le.nsdmax ) return
  if( nsdmax.eq.0 )then
    allocate( sd_id(m),sd_n(m),sd_nmono(m),sd_li(m),sd_cell(m),sd_x(m),sd_y(m),sd_z(m),  &
              sd_r(m),sd_vz(m),sd_re(m),sd_rp(m),sd_rho(m),sd_tf(m),sd_mrime(m),sd_asl(nasl,m) )
    nsdmax = m
    return
  endif
  call growi8(sd_id) ; call growi8(sd_n) ; call growi8(sd_nmono)
  call growi4(sd_li) ; call growi4(sd_cell)
  call growr8(sd_x) ; call growr8(sd_y) ; call growr8(sd_z) ; call growr8(sd_r)
  call growr8(sd_vz) ; call growr8(sd_re) ; call growr8(sd_rp) ; call growr8(sd_rho)
  call growr8(sd_tf) ; call growr8(sd_mrime)
  allocate( tr82(nasl,m) )
  tr82(:,1:nsd) = sd_asl(:,1:nsd)
  call move_alloc(tr82,sd_asl)
  nsdmax = m

  contains

    subroutine growi8(a)
    integer(i8), allocatable, dimension(:), intent(inout) :: a
    allocate( ti8(m) ) ; ti8(1:nsd) = a(1:nsd) ; call move_alloc(ti8,a)
    end subroutine growi8
    subroutine growi4(a)
    integer, allocatable, dimension(:), intent(inout) :: a
    allocate( ti4(m) ) ; ti4(1:nsd) = a(1:nsd) ; call move_alloc(ti4,a)
    end subroutine growi4
    subroutine growr8(a)
    real(r8), allocatable, dimension(:), intent(inout) :: a
    allocate( tr8(m) ) ; tr8(1:nsd) = a(1:nsd) ; call move_alloc(tr8,a)
    end subroutine growr8

  end subroutine sd_alloc

!-----------------------------------------------------------------------
!  counter-based random numbers:  uniform in (0,1) from integer keys
!  (the same on any processor, in any order)

  pure function mul32(a,c) result(r)
  !$acc routine seq
  implicit none
  integer(i8), intent(in) :: a,c
  integer(i8) :: r
  integer(i8), parameter :: m16 = 65535_i8, m32 = 4294967295_i8
  r = iand( a*iand(c,m16) + iand(a*ishft(c,-16),m16)*65536_i8 , m32 )
  end function mul32

  pure function hash32(x0) result(x)
  !$acc routine seq
  implicit none
  integer(i8), intent(in) :: x0
  integer(i8) :: x
  integer(i8), parameter :: m32 = 4294967295_i8
  x = iand(x0,m32)
  x = ieor(x,ishft(x,-16))
  x = mul32(x,2146121005_i8)      ! 0x7feb352d
  x = ieor(x,ishft(x,-15))
  x = mul32(x,2221713035_i8)      ! 0x846ca68b
  x = ieor(x,ishft(x,-16))
  end function hash32

  pure function urand(purpose,key1,key2) result(u)
  !$acc routine seq
  implicit none
  integer, intent(in) :: purpose
  integer(i8), intent(in) :: key1,key2
  real(r8) :: u
  integer(i8) :: h
  integer(i8), parameter :: m32 = 4294967295_i8
  h = hash32( int(purpose,i8)*2654435761_i8 + int(sdm_seed,i8) )
  h = hash32( ieor(h,iand(key1,m32)) )
  h = hash32( ieor(h,ishft(key1,-32)) + 1013904223_i8 )
  h = hash32( ieor(h,iand(key2,m32)) )
  h = hash32( ieor(h,ishft(key2,-32)) + 1664525_i8 )
  u = ( real(h,r8)+0.5_r8 )*2.3283064365386963e-10_r8
  end function urand

!-----------------------------------------------------------------------
!  saturation (SCALE, "EXACT" thermodynamics).  CM1:  qv is a mixing
!  ratio (SCALE:  specific humidity), so the saturation mixing ratio
!  eps*es/(p-es) is used (SCALE:  eps*es/(p-(1-eps)*es))

  pure function psat_liq(t) result(ps)
  !$acc routine seq
  implicit none
  real(r8), intent(in) :: t
  real(r8) :: ps
  ps = psat0*(t/t0)**((cpvap-cliq)/rvap)*exp( lhv00/rvap*(1.0_r8/t0-1.0_r8/t) )
  end function psat_liq

  pure function psat_ice(t) result(ps)
  !$acc routine seq
  implicit none
  real(r8), intent(in) :: t
  real(r8) :: ps
  ps = psat0*(t/t0)**((cpvap-cice)/rvap)*exp( lhs00/rvap*(1.0_r8/t0-1.0_r8/t) )
  end function psat_ice

  pure function qsat_liq(t,p) result(qs)
  !$acc routine seq
  implicit none
  real(r8), intent(in) :: t,p
  real(r8) :: qs,ps
  ps = psat_liq(t)
  qs = epsva*ps/( p-ps )
  end function qsat_liq

  pure function qsat_ice(t,p) result(qs)
  !$acc routine seq
  implicit none
  real(r8), intent(in) :: t,p
  real(r8) :: qs,ps
  ps = psat_ice(t)
  qs = epsva*ps/( p-ps )
  end function qsat_ice

!-----------------------------------------------------------------------
!  location of a position:  global cell indices;  k = 0 below the ground

  subroutine sd_where(x,y,z,ig,jg,k)
  use input, only : nk
  implicit none
  real(r8), intent(in) :: x,y,z
  integer, intent(out) :: ig,jg,k
  integer :: n
  ig = floor(x/dxg)+1
  jg = floor(y/dyg)+1
  if( z.lt.0.0_r8 )then
    k = 0
  else
    n = min(nlook,int(z/dzlook))
    k = klook(n)
    do while( k.lt.nk .and. zfg(k+1).le.z )
      k = k+1
    enddo
    do while( k.gt.1 .and. zfg(k).gt.z )
      k = k-1
    enddo
  endif
  end subroutine sd_where

!-----------------------------------------------------------------------
!  the initial SDs, made per grid cell:  number, positions, aerosol,
!  freezing temperatures all from the cell's global index (so they do
!  not depend on the processors)

  subroutine sdm_make_sds
  use input, only : ni,nj,nk,nx,ny,myid
#ifdef MPI
  use mpi
#endif
  implicit none
  integer :: i,j,k,ig,jg,s,nslot,m,isp,ierr
  integer(i8) :: cg,sid
  real(r8) :: zb,zt,vol,nexp,dens_sd,delta1,delta2,dry_r,n0,sdn_tmp,u
  real(r8) :: n1_amsul,n2_amsul,rb1_amsul,rb2_amsul,sgm1_amsul,sgm2_amsul,rmax_amsul,rmin_amsul
  real(r8) :: n3_nacl,rb3_nacl,sgm3_nacl,rmax_nacl,rmin_nacl
  real(r8) :: area,inas_max,prob_inia,inas_tf,probdens_tf
  real(r8) :: nd1,nd2
  logical :: soluble
  integer :: nbig,nbigall
  real(r8) :: nsdtot,nsdall

  ! soluble aerosol distributions
  if( sdm_aslset.gt.0 )then
    n1_amsul = n1_amsul_derksn ; n2_amsul = n2_amsul_derksn
    rb1_amsul = rb1_amsul_derksn ; rb2_amsul = rb2_amsul_derksn
    sgm1_amsul = sgm1_amsul_derksn ; sgm2_amsul = sgm2_amsul_derksn
    rmax_amsul = rmax_amsul_derksn ; rmin_amsul = rmin_amsul_derksn
  else
    n1_amsul = n1_amsul_zanten ; n2_amsul = n2_amsul_zanten
    rb1_amsul = rb1_amsul_zanten ; rb2_amsul = rb2_amsul_zanten
    sgm1_amsul = sgm1_amsul_zanten ; sgm2_amsul = sgm2_amsul_zanten
    rmax_amsul = rmax_amsul_zanten ; rmin_amsul = rmin_amsul_zanten
  endif
  n3_nacl = n3_nacl_derksn ; rb3_nacl = rb3_nacl_derksn ; sgm3_nacl = sgm3_nacl_derksn
  rmax_nacl = rmax_nacl_derksn ; rmin_nacl = rmin_nacl_derksn

  dens_sd = sdm_inisdnc/sdm_sdnmlvol       ! SDs per m^3
  nsd = 0
  nbig = 0

  do k=1,nk
    zb = max(zfg(k),sdm_zlower)
    zt = min(zfg(k+1),zup)
    if( zt.le.zb ) cycle
    do j=1,nj
    jg = j+joffg
    do i=1,ni
      ig = i+ioffg
      cg = int(ig-1,i8) + int(nx,i8)*( int(jg-1,i8) + int(ny,i8)*int(k-1,i8) )
      vol = dxg*dyg*(zt-zb)*srgz(i,j)
      nexp = dens_sd*vol
      nslot = int(nexp)
      if( urand(RN_CELLN,cg,0_i8).lt.(nexp-nslot) ) nslot = nslot+1
      if( nslot.ge.maxslot )then
        nbig = nbig+1
        nslot = maxslot-1
      endif
      if( nsd+nslot.gt.nsdmax ) call sd_alloc( 2*(nsd+nslot) )
      do s=1,nslot
        sid = cg*maxslot + s
        m = nsd+1
        sd_id(m) = sid
        sd_x(m) = ( ig-1 + urand(RN_X,sid,0_i8) )*dxg
        sd_y(m) = ( jg-1 + urand(RN_Y,sid,0_i8) )*dyg
        sd_z(m) = zb + urand(RN_Z,sid,0_i8)*(zt-zb)
        sd_li(m) = STAT_LIQ
        sd_cell(m) = 0
        sd_r(m) = 1.0e-15_r8
        sd_vz(m) = 0.0_r8
        sd_re(m) = 0.0_r8 ; sd_rp(m) = 0.0_r8 ; sd_rho(m) = 0.0_r8
        sd_mrime(m) = 0.0_r8 ; sd_nmono(m) = 0
        sd_tf(m) = -38.0_r8          ! homogeneous freezing
        sd_asl(:,m) = 0.0_r8
        sd_n(m) = 0
        ! soluble (CCN) or insoluble (dust, ice nuclei)
        soluble = .true.
        if( sdm_cold ) soluble = ( urand(RN_TYPE,sid,0_i8).lt.sdm_ratio_soluble )
        u = urand(RN_ASL,sid,0_i8)
        IF( soluble )THEN
          ! species of this SD (SCALE:  alternating)
          isp = 1
          if( nasl.eq.2 ) isp = 1+min(1,int(2.0_r8*urand(RN_SPEC,sid,0_i8)))
          if( sdm_aslset.eq.12 ) isp = 2
          if( abs(sdm_aslset).eq.1 .or. ( isp.eq.1 .and. abs(sdm_aslset).eq.3 ) )then
            delta1 = log(rmax_amsul)-log(rmin_amsul)
            dry_r  = exp( log(rmin_amsul)+delta1*u )
            sd_asl(isp,m) = F_THRD*ONE_PI*(dry_r*dry_r*dry_r)*rho_amsul
            nd1 = log(dry_r)-log(rb1_amsul)
            nd1 = -(nd1*nd1)/(2.0_r8*log(sgm1_amsul)*log(sgm1_amsul))
            nd2 = log(dry_r)-log(rb2_amsul)
            nd2 = -(nd2*nd2)/(2.0_r8*log(sgm2_amsul)*log(sgm2_amsul))
            n0 = (n1_amsul*exp(nd1))/(sqrt(2.0_r8*ONE_PI)*log(sgm1_amsul))  &
               + (n2_amsul*exp(nd2))/(sqrt(2.0_r8*ONE_PI)*log(sgm2_amsul))
            delta1 = dens_sd/real(nasl,r8)
            delta2 = 1.0_r8/(log(rmax_amsul)-log(rmin_amsul))
            sdn_tmp = n0/(delta1*delta2)
          else
            delta1 = log(rmax_nacl)-log(rmin_nacl)
            dry_r  = exp( log(rmin_nacl)+delta1*u )
            sd_asl(isp,m) = F_THRD*ONE_PI*(dry_r*dry_r*dry_r)*rho_nacl
            nd1 = log(dry_r)-log(rb3_nacl)
            nd1 = -(nd1*nd1)/(2.0_r8*log(sgm3_nacl)*log(sgm3_nacl))
            n0 = (n3_nacl*exp(nd1))/(sqrt(2.0_r8*ONE_PI)*log(sgm3_nacl))
            delta1 = dens_sd/real(nasl,r8)
            if( sdm_aslset.eq.12 ) delta1 = dens_sd
            delta2 = 1.0_r8/(log(rmax_nacl)-log(rmin_nacl))
            sdn_tmp = n0/(delta1*delta2)
          endif
          sdn_tmp = sdn_tmp*sdm_fctr2multi
          if( sdm_cold ) sdn_tmp = sdn_tmp/sdm_ratio_soluble
          sd_n(m) = nint(sdn_tmp,i8)
        ELSE
          ! mineral dust internally mixed with (NH4)2SO4 (van Zanten sizes)
          delta1 = log(rmax_amsul_zanten)-log(rmin_amsul_zanten)
          dry_r  = exp( log(rmin_amsul_zanten)+delta1*u )
          sd_asl(1,m) = F_THRD*ONE_PI*(dry_r*dry_r*dry_r)*rho_amsul
          sd_tf(m) = sdm_tfmin+(sdm_tfmax-sdm_tfmin)*urand(RN_TF,sid,0_i8)
          nd1 = log(dry_r)-log(rb1_amsul_zanten)
          nd1 = -(nd1*nd1)/(2.0_r8*log(sgm1_amsul_zanten)*log(sgm1_amsul_zanten))
          nd2 = log(dry_r)-log(rb2_amsul_zanten)
          nd2 = -(nd2*nd2)/(2.0_r8*log(sgm2_amsul_zanten)*log(sgm2_amsul_zanten))
          n0 = (sdm_n_mdust*(n1_amsul_zanten/(n1_amsul_zanten+n2_amsul_zanten))*exp(nd1))  &
                 /(sqrt(2.0_r8*ONE_PI)*log(sgm1_amsul_zanten))                           &
             + (sdm_n_mdust*(n2_amsul_zanten/(n1_amsul_zanten+n2_amsul_zanten))*exp(nd2))  &
                 /(sqrt(2.0_r8*ONE_PI)*log(sgm2_amsul_zanten))
          delta1 = (1.0_r8-sdm_ratio_soluble)*dens_sd
          delta2 = 1.0_r8/(log(rmax_amsul_zanten)-log(rmin_amsul_zanten))
          sdn_tmp = n0/(delta1*delta2)
          area = ONE_PI*sdm_mdust_dia**2
          if( urand(RN_INIA,sid,0_i8).lt.sdm_iniasd_ratio )then
            ! IN-inactive above the homogeneous freezing limit
            inas_max = a0_N12*exp(-a1_N12*sdm_tfmin+a2_N12)
            prob_inia = exp(-area*inas_max)
            sdn_tmp = sdn_tmp*prob_inia/sdm_iniasd_ratio
            sd_tf(m) = -38.0_r8
          else
            inas_tf = a0_N12*exp(-a1_N12*sd_tf(m)+a2_N12)
            probdens_tf = area*a1_N12*inas_tf*exp(-area*inas_tf)
            sdn_tmp = sdn_tmp*probdens_tf*(sdm_tfmax-sdm_tfmin)/(1.0_r8-sdm_iniasd_ratio)
          endif
          if( sdn_tmp.gt.1.0_r8 )then
            sd_n(m) = nint(sdn_tmp,i8)
          else
            ! rare events
            sd_n(m) = 0
            if( urand(RN_RARE,sid,0_i8).lt.sdn_tmp ) sd_n(m) = 1
          endif
        ENDIF
        if( sd_n(m).gt.0 ) nsd = m
      enddo
    enddo
    enddo
  enddo

  call sdm_sort(.false.)

  nsdtot = nsd
#ifdef MPI
  call MPI_ALLREDUCE(nsdtot,nsdall,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
  call MPI_ALLREDUCE(nbig,nbigall,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
#else
  nsdall = nsdtot
  nbigall = nbig
#endif
  if( myid.eq.0 )then
    print *
    print *,'  SDM:  initial super-droplets = ',nint(nsdall)
    if( nbigall.gt.0 ) print *,'  SDM:  ',nbigall,' cells limited to ',maxslot-1,' SDs'
    print *
  endif

  end subroutine sdm_make_sds

!-----------------------------------------------------------------------
!  sort the SDs by local cell, then identity;  SDs with n = 0 (or flagged
!  by sd_cell = -1) are dropped.  Cells:  c = i + (j-1)*ni + k*ni*nj,
!  k = 0 below the ground;  cstart(c), ccount(c)

  subroutine sdm_sort(dropbelow)
  use input, only : ni,nj,nk
  implicit none
  logical, intent(in) :: dropbelow
  integer, allocatable, dimension(:) :: perm,pos
  integer :: n,m,c,ig,jg,k,i,j,a,b,ntot
  integer(i8) :: key

  ! cell of each SD
  do n=1,nsd
    if( sd_n(n).le.0 .or. sd_cell(n).lt.0 )then
      sd_cell(n) = ncell+1
    else
      call sd_where(sd_x(n),sd_y(n),sd_z(n),ig,jg,k)
      i = ig-ioffg
      j = jg-joffg
      if( i.lt.1 .or. i.gt.ni .or. j.lt.1 .or. j.gt.nj )then
        ! not this process's:  should not happen after sdm_exchange
        print *,'  SDM:  SD outside its process ',sd_x(n),sd_y(n),sd_z(n),ig,jg
        call stopcm1
      endif
      if( k.eq.0 .and. dropbelow )then
        sd_cell(n) = ncell+1
      else
        sd_cell(n) = i+(j-1)*ni+k*ni*nj
      endif
    endif
  enddo
  ! counting sort by cell
  ccount = 0
  do n=1,nsd
    ccount(sd_cell(n)) = ccount(sd_cell(n))+1
  enddo
  cstart(1) = 1
  do c=2,ncell+1
    cstart(c) = cstart(c-1)+ccount(c-1)
  enddo
  allocate( perm(nsd) , pos(ncell+1) )
  pos = cstart
  do n=1,nsd
    c = sd_cell(n)
    perm(pos(c)) = n
    pos(c) = pos(c)+1
  enddo
  ! within each cell:  by identity (insertion sort;  few SDs per cell)
  do c=1,ncell
    a = cstart(c)
    b = cstart(c)+ccount(c)-1
    do m=a+1,b
      n = perm(m)
      key = sd_id(n)
      i = m-1
      do while( i.ge.a )
        if( sd_id(perm(i)).le.key ) exit
        perm(i+1) = perm(i)
        i = i-1
      enddo
      perm(i+1) = n
    enddo
  enddo
  ntot = cstart(ncell+1)-1
  call sd_permute(perm,ntot)
  nsd = ntot
  ccount(ncell+1) = 0
  deallocate( perm , pos )

  end subroutine sdm_sort

!-----------------------------------------------------------------------
!  reorder the SD arrays:  new SD m = old SD perm(m), m = 1..nn

  subroutine sd_permute(perm,nn)
  implicit none
  integer, intent(in) :: nn
  integer, intent(in), dimension(:) :: perm
  integer(i8), allocatable, dimension(:) :: ti8
  integer,     allocatable, dimension(:) :: ti4
  real(r8),    allocatable, dimension(:) :: tr8
  real(r8),    allocatable, dimension(:,:) :: tr82
  integer :: m

  allocate( ti8(nn) , ti4(nn) , tr8(nn) , tr82(nasl,nn) )
  do m=1,nn ; ti8(m) = sd_id(perm(m))    ; enddo ; sd_id(1:nn)    = ti8
  do m=1,nn ; ti8(m) = sd_n(perm(m))     ; enddo ; sd_n(1:nn)     = ti8
  do m=1,nn ; ti8(m) = sd_nmono(perm(m)) ; enddo ; sd_nmono(1:nn) = ti8
  do m=1,nn ; ti4(m) = sd_li(perm(m))    ; enddo ; sd_li(1:nn)    = ti4
  do m=1,nn ; ti4(m) = sd_cell(perm(m))  ; enddo ; sd_cell(1:nn)  = ti4
  do m=1,nn ; tr8(m) = sd_x(perm(m))     ; enddo ; sd_x(1:nn)     = tr8
  do m=1,nn ; tr8(m) = sd_y(perm(m))     ; enddo ; sd_y(1:nn)     = tr8
  do m=1,nn ; tr8(m) = sd_z(perm(m))     ; enddo ; sd_z(1:nn)     = tr8
  do m=1,nn ; tr8(m) = sd_r(perm(m))     ; enddo ; sd_r(1:nn)     = tr8
  do m=1,nn ; tr8(m) = sd_vz(perm(m))    ; enddo ; sd_vz(1:nn)    = tr8
  do m=1,nn ; tr8(m) = sd_re(perm(m))    ; enddo ; sd_re(1:nn)    = tr8
  do m=1,nn ; tr8(m) = sd_rp(perm(m))    ; enddo ; sd_rp(1:nn)    = tr8
  do m=1,nn ; tr8(m) = sd_rho(perm(m))   ; enddo ; sd_rho(1:nn)   = tr8
  do m=1,nn ; tr8(m) = sd_tf(perm(m))    ; enddo ; sd_tf(1:nn)    = tr8
  do m=1,nn ; tr8(m) = sd_mrime(perm(m)) ; enddo ; sd_mrime(1:nn) = tr8
  do m=1,nn ; tr82(:,m) = sd_asl(:,perm(m)) ; enddo ; sd_asl(:,1:nn) = tr82
  deallocate( ti8 , ti4 , tr8 , tr82 )

  end subroutine sd_permute

!-----------------------------------------------------------------------
!  one CM1 time step

  subroutine sdm_driver(nstep,dt,u3d,v3d,w3d,th0,th3d,pi0,pp3d,prs,rho,q3d,  &
                        rain,prate,ruh,rvh,train,zf)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,numq,nrain
  use constants, only : rd,reps,cp,lv1,lv2,ls1,ls2
  implicit none
  integer, intent(in) :: nstep
  real, intent(in) :: dt
  real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
  real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: v3d
  real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: w3d
  real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: th0,pi0,prs
  real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: th3d,pp3d,rho
  real, intent(inout), dimension(ib:ie,jb:je,kb:ke,numq) :: q3d
  real, intent(inout), dimension(ib:ie,jb:je,nrain) :: rain
  real, intent(inout), dimension(ib:ie,jb:je) :: prate
  real, intent(in), dimension(ib:ie) :: ruh
  real, intent(in), dimension(jb:je) :: rvh
  double precision, intent(inout) :: train
  real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf

  ! the state the SDs see:  theta (full), qv, T, p, density (dry, moist)
  real(r8), allocatable, dimension(:,:,:) :: th,qv,tt,pp,rhod,rhom,pii
  ! winds:  west, east faces (u);  south, north (v);  bottom, top (w);
  ! one halo point
  real, allocatable, dimension(:,:,:) :: uw,ue,vs,vn,wb,wt
  real(r8), allocatable, dimension(:,:) :: prec
  real(r8), allocatable, dimension(:,:,:) :: dm      ! change of water mass per cell (kg/m^3)
  integer :: nproc(5),nmax,t,p,i,j,k,n
  real(r8) :: dtp(5),pmm
  logical :: due(5)
  integer(i8) :: stepkey

  if( .not. initialized ) call sdm_init(zf)

  allocate( th(ni,nj,nk),qv(ni,nj,nk),tt(ni,nj,nk),pp(ni,nj,nk),rhod(ni,nj,nk),  &
            rhom(ni,nj,nk),pii(ni,nj,nk),dm(ni,nj,nk) )
  allocate( prec(ni,nj) )
  prec = 0.0_r8
  do k=1,nk
  do j=1,nj
  do i=1,ni
    th(i,j,k)   = th0(i,j,k)+th3d(i,j,k)
    qv(i,j,k)   = q3d(i,j,k,1)
    pii(i,j,k)  = pi0(i,j,k)+pp3d(i,j,k)
    pp(i,j,k)   = prs(i,j,k)
    rhod(i,j,k) = rho(i,j,k)
  enddo
  enddo
  enddo
  call sdm_state

  if( .not. made )then
    ! the initial SDs (SCALE:  sdm_iniset):  aerosol, then one
    ! condensation step and freezing, without changing vapor and theta
    call sdm_make_sds
    call sdm_condevp(sdm_dtcmph(1),tt,pp,qv,dm)
    if( sdm_cold ) call sdm_meltfreeze(tt,pp,qv,dm)
    made = .true.
  endif

  ! winds with one halo point
  allocate( uw(ib:ie,jb:je,kb:ke),ue(ib:ie,jb:je,kb:ke),vs(ib:ie,jb:je,kb:ke),  &
            vn(ib:ie,jb:je,kb:ke),wb(ib:ie,jb:je,kb:ke),wt(ib:ie,jb:je,kb:ke) )
  uw = 0.0 ; ue = 0.0 ; vs = 0.0 ; vn = 0.0 ; wb = 0.0 ; wt = 0.0
  do k=1,nk
  do j=1,nj
  do i=1,ni
    uw(i,j,k) = u3d(i,j,k)
    ue(i,j,k) = u3d(i+1,j,k)
    vs(i,j,k) = v3d(i,j,k)
    vn(i,j,k) = v3d(i,j+1,k)
    wb(i,j,k) = w3d(i,j,k)
    wt(i,j,k) = w3d(i,j,k+1)
  enddo
  enddo
  enddo
  if( sdter )then
    ! terrain:  the vertical velocity in the coordinate (sigma-dot)
    do j=1,nj
    do i=1,ni
      do k=1,nk
        wb(i,j,k) = sdot(i,j,k)
        wt(i,j,k) = sdot(i,j,k+1)
      enddo
    enddo
    enddo
  endif
  call xs(uw) ; call xs(ue) ; call xs(vs) ; call xs(vn) ; call xs(wb) ; call xs(wt)

  ! substeps:  process p runs nproc(p) times, evenly spread over nmax
  do p=1,5
    nproc(p) = max(1,nint(dt/sdm_dtcmph(p)))
    dtp(p) = dt/real(nproc(p),r8)
  enddo
  nmax = maxval(nproc)
  if( nmax.ge.1000 )then
    print *,'  SDM:  more than 999 substeps per time step;  increase sdm_dtcmph '
    call stopcm1
  endif

  DO t=1,nmax

    do p=1,5
      due(p) = ( (t*nproc(p))/nmax .gt. ((t-1)*nproc(p))/nmax )
    enddo
    stepkey = int(nstep,i8)*1000_i8+t

    ! CM1:  SCALE's order:  motion, melting/freezing, condensation,
    ! deposition/sublimation, coalescence
    IF( due(3) )THEN
      call sdm_vterm(tt,pp,rhom)
      call sdm_move(dtp(3),uw,ue,vs,vn,wb,wt,prec)
    ENDIF

    IF( sdm_cold .and. due(4) )THEN
      call sdm_meltfreeze(tt,pp,qv,dm)
      call fluid_update(dm,'f')
    ENDIF

    IF( due(1) )THEN
      call sdm_condevp(dtp(1),tt,pp,qv,dm)
      call fluid_update(dm,'v')
    ENDIF

    IF( sdm_cold .and. due(5) )THEN
      call sdm_vterm(tt,pp,rhom)
      call sdm_subldep(dtp(5),tt,pp,qv,rhom,dm)
      call fluid_update(dm,'s')
    ENDIF

    IF( due(2) )THEN
      call sdm_vterm(tt,pp,rhom)
      call sdm_coales(dtp(2),stepkey,tt,pp,qv,rhom,dm)
      if( sdm_cold ) call fluid_update(dm,'f')
    ENDIF

  ENDDO

  ! back to CM1
  do k=1,nk
  do j=1,nj
  do i=1,ni
    th3d(i,j,k) = th(i,j,k)-th0(i,j,k)
    q3d(i,j,k,1) = qv(i,j,k)
    rho(i,j,k) = prs(i,j,k)/( rd*th(i,j,k)*pii(i,j,k)*(1.0+q3d(i,j,k,1)*reps) )
  enddo
  enddo
  enddo
  call sdm_sd2q(rho,q3d)
  do j=1,nj
  do i=1,ni
    pmm = prec(i,j)                ! mm (kg/m^2) in this step
    do n=1,nrain
      rain(i,j,n) = rain(i,j,n) + 0.1*pmm
    enddo
    prate(i,j) = pmm/dt
    train = train + pmm*ruh(i)*rvh(j)*dxg*dyg
  enddo
  enddo

  deallocate( th,qv,tt,pp,rhod,rhom,pii,dm,prec,uw,ue,vs,vn,wb,wt )

  contains

    ! T and moist density from theta, qv
    ! sigma-dot at the w point (i,j,kk);  0 at the ground and the top
    real function sdot(i,j,kk)
    use input, only : nk,zt,dzsdt
    integer, intent(in) :: i,j,kk
    real(r8) :: r1,r2,uu,vv,gt
    if( kk.le.1 .or. kk.ge.nk+1 )then
      sdot = 0.0
      return
    endif
    ! u, v at the column, interpolated to the w level (as rrw, solve2.F)
    r2 = (zfg(kk)-0.5_r8*(zfg(kk-1)+zfg(kk)))/(0.5_r8*(zfg(kk+1)-zfg(kk-1)))
    r1 = 1.0_r8-r2
    uu = 0.5_r8*( r2*(u3d(i,j,kk  )+u3d(i+1,j,kk  )) + r1*(u3d(i,j,kk-1)+u3d(i+1,j,kk-1)) )
    vv = 0.5_r8*( r2*(v3d(i,j,kk  )+v3d(i,j+1,kk  )) + r1*(v3d(i,j,kk-1)+v3d(i,j+1,kk-1)) )
    gt = 0.0_r8
    if( allocated(dzsdt) ) gt = dzsdt(i,j)
    sdot = sgz(i,j)*( w3d(i,j,kk) - (1.0_r8-zfg(kk)/zt)*( uu*sdzdx(i,j) + vv*sdzdy(i,j) + gt ) )
    end function sdot

    subroutine sdm_state
    integer :: i,j,k
    do k=1,nk
    do j=1,nj
    do i=1,ni
      tt(i,j,k) = th(i,j,k)*pii(i,j,k)
      rhom(i,j,k) = rhod(i,j,k)*(1.0_r8+qv(i,j,k))
    enddo
    enddo
    enddo
    end subroutine sdm_state

    ! water mass dm (kg/m^3) moved from vapor ('v' condensation, 's'
    ! deposition) or from liquid ('f' freezing) to the SDs
    subroutine fluid_update(dm,kind)
    real(r8), intent(in), dimension(ni,nj,nk) :: dm
    character(len=1), intent(in) :: kind
    integer :: i,j,k
    real(r8) :: lat
    do k=1,nk
    do j=1,nj
    do i=1,ni
      if( dm(i,j,k).ne.0.0_r8 )then
        if( kind.eq.'v' )then
          lat = lv1-lv2*tt(i,j,k)
          qv(i,j,k) = qv(i,j,k)-dm(i,j,k)/rhod(i,j,k)
        elseif( kind.eq.'s' )then
          lat = ls1-ls2*tt(i,j,k)
          qv(i,j,k) = qv(i,j,k)-dm(i,j,k)/rhod(i,j,k)
        else
          lat = (ls1-ls2*tt(i,j,k))-(lv1-lv2*tt(i,j,k))
        endif
        th(i,j,k) = th(i,j,k)+lat*dm(i,j,k)/(rhod(i,j,k)*cp*pii(i,j,k))
      endif
    enddo
    enddo
    enddo
    call sdm_state
    end subroutine fluid_update

    subroutine xs(f)
    use comm_module, only : prepcorners
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: f
    call prepcorners(f,nw1,nw2,ne1,ne2,sw1,sw2,se1,se2,  &
                       pw1,pw2,pe1,pe2,ps1,ps2,pn1,pn2,reqs_p,1)
    end subroutine xs

  end subroutine sdm_driver

!-----------------------------------------------------------------------
!  local cell indices of SD n (from sd_cell)

  pure subroutine sd_ijk(c,i,j,k,ni,nj)
  !$acc routine seq
  implicit none
  integer, intent(in) :: c,ni,nj
  integer, intent(out) :: i,j,k
  integer :: m
  k = (c-1)/(ni*nj)
  m = c-1-k*ni*nj
  j = m/ni+1
  i = m-(j-1)*ni+1
  end subroutine sd_ijk

!-----------------------------------------------------------------------
!  terminal velocities (SCALE:  sdm_getvz_liq, sdm_getvz_ice,
!  "no_interpolation":  the values of the SD's cell)

  subroutine sdm_vterm(tt,pp,rhom)
  use input, only : ni,nj,nk
  implicit none
  real(r8), intent(in), dimension(ni,nj,nk) :: tt,pp,rhom
  real(r8), parameter :: grav = 9.80665e+2_r8      ! cm/s^2
  real(r8), parameter :: rhow = 1.0_r8             ! g/cm^3
  real(r8), parameter :: lb4l = 6.62e-6_r8, pb4l = 1013.25_r8, tb4l = 293.15_r8, visb4l = 1.818e-4_r8
  real(r8), parameter :: m2cm = 1.e+2_r8, cm2m = 1.e-2_r8, pa2hpa = 1.e-2_r8, kgm2gcm = 1.e-3_r8
  integer :: n,i,j,k
  real(r8) :: sd_dia,sd_l,sd_p,sd_rd,sd_sigma,sd_t,sd_visco,bond,csc,gxdrow,nda,npp,nre
  real(r8) :: c1,c2,c3,x1,x2,x3,y,tau,tdeg
  real(r8) :: sd_dvisc,sd_maxD,sd_mass,sd_phi,var_k,sd_area,sd_area_ratio_q

  !$acc parallel loop gang vector private(i,j,k,sd_dia,sd_l,sd_p,sd_rd,sd_sigma,sd_t,sd_visco,bond,csc, &
  !$acc   gxdrow,nda,npp,nre,c1,c2,c3,x1,x2,x3,y,tau,tdeg,sd_dvisc,sd_maxD,sd_mass,sd_phi,var_k,sd_area, &
  !$acc   sd_area_ratio_q)
  do n=1,nsd
    call sd_ijk(sd_cell(n),i,j,k,ni,nj)
    if( k.lt.1 )then
      sd_vz(n) = 0.0_r8
      cycle
    endif
    sd_t = tt(i,j,k)
    tdeg = sd_t-t0
    IF( sd_li(n).eq.STAT_LIQ )THEN
      sd_dia = 2.0_r8*sd_r(n)*m2cm
      sd_rd = rhom(i,j,k)*kgm2gcm
      gxdrow = grav*(rhow-sd_rd)
      sd_p = pp(i,j,k)*pa2hpa
      if( tdeg.ge.0.0_r8 )then
        sd_visco = ( 1.7180_r8 + 4.9e-3_r8*tdeg )*1.e-4_r8
      else
        sd_visco = ( 1.7180_r8 + 4.9e-3_r8*tdeg - 1.2e-5_r8*tdeg*tdeg )*1.e-4_r8
      endif
      if( sd_dia.le.1.9e-3_r8 )then
        sd_l = lb4l*(sd_visco/visb4l)*(pb4l/sd_p)*sqrt(sd_t/tb4l)
        c1  = gxdrow/( 18.0_r8*sd_visco )
        csc = 1.0_r8 + 2.510_r8*( sd_l/sd_dia )
        sd_vz(n) = c1*csc*sd_dia*sd_dia*cm2m
      elseif( sd_dia.le.1.07e-1_r8 )then
        sd_l = lb4l*(sd_visco/visb4l)*(pb4l/sd_p)*sqrt(sd_t/tb4l)
        c2 = sd_rd*(4.0_r8*gxdrow)/(3.0_r8*sd_visco*sd_visco)
        nda = c2*sd_dia*sd_dia*sd_dia
        csc = 1.0_r8 + 2.510_r8*( sd_l/sd_dia )
        x1 = log(nda)
        x2 = x1*x1
        x3 = x1*x2
        y  = vz_b(1) + vz_b(2)*(x1) + vz_b(3)*(x2) + vz_b(4)*(x3)  &
           + vz_b(5)*(x2*x2) + vz_b(6)*(x3*x2) + vz_b(7)*(x3*x3)
        nre = csc*exp(y)
        sd_vz(n) = (sd_visco*nre)/(sd_rd*sd_dia)*cm2m
      else
        sd_dia = min(sd_dia,7.0e-1_r8)     ! Beard (1976):  d < 7 mm
        tau = 1.0_r8 - sd_t/647.0960_r8
        sd_sigma = 0.23580_r8*exp( 1.2560_r8*log(tau) )*( 1.00_r8 - 0.6250_r8*tau )
        if( sd_t.lt.267.50_r8 )then
          tau = tanh( (sd_t-243.90_r8)/35.350_r8 )
          sd_sigma = sd_sigma - 2.854e-3_r8*tau + 1.666e-3_r8
        endif
        sd_sigma = sd_sigma*1.e+3_r8
        c3 = (4.0_r8*gxdrow)/(3.0_r8*sd_sigma)
        bond = c3*sd_dia*sd_dia
        npp = (sd_rd*sd_rd)*(sd_sigma*sd_sigma*sd_sigma)/(gxdrow*sd_visco*sd_visco*sd_visco*sd_visco)
        npp = exp( O_SIX*log(npp) )
        x1 = log( bond*npp )
        x2 = x1*x1
        x3 = x1*x2
        y  = vz_c(1) + vz_c(2)*(x1) + vz_c(3)*(x2) + vz_c(4)*(x3) + vz_c(5)*(x2*x2) + vz_c(6)*(x3*x2)
        nre = npp*exp(y)
        sd_vz(n) = (sd_visco*nre)/(sd_rd*sd_dia)*cm2m
      endif
    ELSE
      sd_rd = rhom(i,j,k)
      sd_maxD = 2.0_r8*max(sd_re(n),sd_rp(n))
      if( tdeg.ge.0.0_r8 )then
        sd_dvisc = ( 1.7180_r8 + 4.9e-3_r8*tdeg )*1.e-5_r8
      else
        sd_dvisc = ( 1.718_r8 + 4.9e-3_r8*tdeg - 1.2e-5_r8*tdeg*tdeg )*1.e-5_r8
      endif
      sd_mass = F_THRD*ONE_PI*sd_re(n)**2*sd_rp(n)*sd_rho(n)
      sd_phi = sd_rp(n)/sd_re(n)
      var_k = exp( -var_k_coef*sd_phi )
      sd_area = ONE_PI*sd_re(n)*(sd_maxD/2.0_r8)*(sd_rho(n)/rhoi_mks)**var_k
      sd_area_ratio_q = sd_area/(ONE_PI*sd_re(n)*(sd_maxD/2.0_r8))
      sd_vz(n) = terminal_vel_bohm_1992(sd_rd,sd_dvisc,sd_mass,sd_area_ratio_q,2.0_r8*sd_re(n),sd_phi)
    ENDIF
  enddo

  end subroutine sdm_vterm

  pure function terminal_vel_bohm_1992(sd_rd,sd_dvisc,sd_mass,sd_area_ratio_q,sd_chard,sd_phi) result(sd_vz)
  !$acc routine seq
  implicit none
  real(r8), intent(in) :: sd_rd,sd_dvisc,sd_mass,sd_area_ratio_q,sd_chard,sd_phi
  real(r8) :: sd_vz
  real(r8), parameter :: X0 = 2.8e6_r8
  real(r8) :: n_X,sf_k,drag_gamma,C_DPS,C_DP,C_DO,var_beta,var_gamma,nre
  n_X = (sd_rd/sd_dvisc**2)*(8.0_r8*sd_mass*grav_mks)/ONE_PI/max(sd_phi,1.0_r8)  &
        /max(sd_area_ratio_q**0.25_r8,sd_area_ratio_q)
  n_X = n_X*(1.0_r8+(n_X/X0)**2)/(1.0_r8+1.6_r8*(n_X/X0)**2)
  sf_k = min( max(0.82_r8+0.18_r8*sd_phi,0.85_r8), 0.37_r8+0.63_r8/sqrt(sd_phi),  &
              1.33_r8/(max(log(sd_phi),0.0_r8)+1.19_r8) )
  drag_gamma = max(1.0_r8, min(1.98_r8, 3.76_r8 - 8.41_r8*sd_phi + 9.18_r8*sd_phi**2 - 3.53_r8*sd_phi**3) )
  C_DPS = max( 0.292_r8*sf_k*drag_gamma, 0.492_r8-0.2_r8/sqrt(sd_phi) )
  C_DP  = max( 1.0_r8, sd_area_ratio_q*(1.46_r8*sd_area_ratio_q-0.46_r8) )*C_DPS
  C_DO = 4.5_r8*sf_k**2*max(sd_phi,1.0_r8)
  var_beta = sqrt(1.0_r8 + (C_DP/(6.0_r8*sf_k))*sqrt(n_X/C_DP)) - 1.0_r8
  var_gamma = (C_DO-C_DP)/(4.0_r8*C_DP)
  nre = (6.0_r8*sf_k/C_DP)*var_beta**2
  nre = nre*( 1.0_r8 + 2.0_r8*var_beta*exp(-var_beta*var_gamma)/(2.0_r8+var_beta)/(1.0_r8+var_beta))
  sd_vz = sd_dvisc*nre/sd_rd/sd_chard
  end function terminal_vel_bohm_1992

!-----------------------------------------------------------------------
!  motion (SCALE:  sdm_getvel_simple_linear, sdm_move twice (Heun),
!  sdm_boundary, sdm_jdginvdv, sdm_sd2prec):  the wind is linear
!  between the faces in its own direction, uniform across the cell in
!  the others;  w minus the terminal velocity (fixed in the step)

  subroutine sdm_move(dtadv,uw,ue,vs,vn,wb,wt,prec)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk
  implicit none
  real(r8), intent(in) :: dtadv
  real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: uw,ue,vs,vn,wb,wt
  real(r8), intent(inout), dimension(ni,nj) :: prec
  integer :: n,c,i,j,k,ig,jg,kk
  real(r8) :: u1,v1,w1,u2,v2,w2,x1,y1,z1,vt,g1,g2
  real(r8) :: dmass

  !$acc parallel loop gang vector private(ig,jg,kk,u1,v1,w1,u2,v2,w2,x1,y1,z1,vt,g1,g2)
  do n=1,nsd
    if( sd_z(n).lt.0.0_r8 ) cycle
    vt = sd_vz(n)
    call sd_vel(sd_x(n),sd_y(n),sd_z(n),u1,v1,w1,g1)
    x1 = sd_x(n)+u1*dtadv
    y1 = sd_y(n)+v1*dtadv
    z1 = sd_z(n)+(w1-g1*vt)*dtadv
    z1 = max(z1,0.0_r8)                    ! SCALE:  rk >= ground for the second evaluation
    call sd_vel(x1,y1,z1,u2,v2,w2,g2)
    sd_x(n) = sd_x(n)+0.5_r8*(u1+u2)*dtadv
    sd_y(n) = sd_y(n)+0.5_r8*(v1+v2)*dtadv
    sd_z(n) = sd_z(n)+(0.5_r8*(w1+w2)-0.5_r8*(g1+g2)*vt)*dtadv
  enddo

  ! above sdm_zupper:  removed (SCALE);  below the ground:  precipitation
  do n=1,nsd
    if( sd_z(n).ge.zup ) sd_cell(n) = -1
  enddo

  call sdm_exchange

  call sdm_sort(.false.)

  ! precipitation:  the SDs below the ground (cells k = 0), in order
  do j=1,nj
  do i=1,ni
    c = i+(j-1)*ni
    do n=cstart(c),cstart(c)+ccount(c)-1
      if( sd_li(n).eq.STAT_LIQ )then
        dmass = F_THRD*ONE_PI*sd_r(n)**3*rhow_mks
      else
        dmass = F_THRD*ONE_PI*sd_re(n)**2*sd_rp(n)*sd_rho(n)
      endif
      prec(i,j) = prec(i,j) + dmass*real(sd_n(n),r8)/(dxg*dyg)
      sd_n(n) = 0
    enddo
  enddo
  enddo
  call sdm_sort(.true.)

  contains

    ! wind at a position (this process's cells and one halo point)
    ! (g:  d(sigma)/dz of the column, for the terminal velocity)
    subroutine sd_vel(x,y,z,u,v,w,g)
    real(r8), intent(in) :: x,y,z
    real(r8), intent(out) :: u,v,w,g
    integer :: ig,jg,k,i,j
    real(r8) :: fx,fy,fz
    call sd_where(x,y,max(z,0.0_r8),ig,jg,k)
    i = ig-ioffg
    j = jg-joffg
    i = max(0,min(ni+1,i))
    j = max(0,min(nj+1,j))
    k = max(1,k)
    fx = x/dxg-real(ig-1,r8)
    fy = y/dyg-real(jg-1,r8)
    fz = (max(z,0.0_r8)-zfg(k))/dzc(k)
    fx = max(0.0_r8,min(1.0_r8,fx))
    fy = max(0.0_r8,min(1.0_r8,fy))
    fz = max(0.0_r8,min(1.0_r8,fz))
    u = (1.0_r8-fx)*uw(i,j,k)+fx*ue(i,j,k)
    v = (1.0_r8-fy)*vs(i,j,k)+fy*vn(i,j,k)
    w = (1.0_r8-fz)*wb(i,j,k)+fz*wt(i,j,k)
    g = sgz(i,j)
    end subroutine sd_vel

  end subroutine sdm_move

!-----------------------------------------------------------------------
!  SDs that left this process:  periodic wrap, removal at open
!  boundaries, then to the neighbours (x, then y)

  subroutine sdm_exchange
  use input, only : ni,nj,nx,ny,myid,mywest,myeast,mysouth,mynorth,nodex,nodey
#ifdef MPI
  use mpi
#endif
  implicit none
  integer :: n,ig,jg,k

  ! periodic wrap, removal at open boundaries
  do n=1,nsd
    if( sd_cell(n).lt.0 ) cycle
    if( perx )then
      if( sd_x(n).lt.0.0_r8 ) sd_x(n) = sd_x(n)+xlen
      if( sd_x(n).ge.xlen ) sd_x(n) = sd_x(n)-xlen
    else
      if( sd_x(n).lt.0.0_r8 .or. sd_x(n).ge.xlen ) sd_cell(n) = -1
    endif
    if( pery )then
      if( sd_y(n).lt.0.0_r8 ) sd_y(n) = sd_y(n)+ylen
      if( sd_y(n).ge.ylen ) sd_y(n) = sd_y(n)-ylen
    else
      if( sd_y(n).lt.0.0_r8 .or. sd_y(n).ge.ylen ) sd_cell(n) = -1
    endif
  enddo
  ! drop the removed ones (sdm_sort cannot locate them)
  call sd_compact

#ifdef MPI
  if( nodex.gt.1 ) call shift(1)
  if( nodey.gt.1 ) call shift(2)
#endif

  contains

#ifdef MPI
    ! send SDs east/west (dir = 1) or north/south (dir = 2)
    subroutine shift(dir)
    integer, intent(in) :: dir
    real(r8), allocatable, dimension(:,:) :: sbm,sbp,rbm,rbp
    integer :: nm,np,rm,rp,n,m,ierr,dstm,dstp
    integer :: reqs(4),stat(MPI_STATUS_SIZE,4)
    integer :: g
    if( dir.eq.1 )then
      dstm = mywest ; dstp = myeast
    else
      dstm = mysouth ; dstp = mynorth
    endif
    nm = 0 ; np = 0
    do n=1,nsd
      g = gidx(n,dir)
      if( g.lt.1 ) nm = nm+1
      if( g.gt.0 .and. g.gt.lim(dir) ) np = np+1
    enddo
    allocate( sbm(nattr,max(1,nm)) , sbp(nattr,max(1,np)) )
    nm = 0 ; np = 0
    m = 0
    do n=1,nsd
      g = gidx(n,dir)
      if( g.lt.1 )then
        nm = nm+1
        call pack1(n,sbm(:,nm))
      elseif( g.gt.lim(dir) )then
        np = np+1
        call pack1(n,sbp(:,np))
      else
        m = m+1
        if( m.ne.n ) call copy1(n,m)
      endif
    enddo
    nsd = m
    ! counts
    call MPI_SENDRECV(nm,1,MPI_INTEGER,dstm,51,rp,1,MPI_INTEGER,dstp,51,MPI_COMM_WORLD,stat(:,1),ierr)
    call MPI_SENDRECV(np,1,MPI_INTEGER,dstp,52,rm,1,MPI_INTEGER,dstm,52,MPI_COMM_WORLD,stat(:,1),ierr)
    allocate( rbm(nattr,max(1,rm)) , rbp(nattr,max(1,rp)) )
    call MPI_IRECV(rbp,nattr*rp,MPI_DOUBLE_PRECISION,dstp,53,MPI_COMM_WORLD,reqs(1),ierr)
    call MPI_IRECV(rbm,nattr*rm,MPI_DOUBLE_PRECISION,dstm,54,MPI_COMM_WORLD,reqs(2),ierr)
    call MPI_ISEND(sbm,nattr*nm,MPI_DOUBLE_PRECISION,dstm,53,MPI_COMM_WORLD,reqs(3),ierr)
    call MPI_ISEND(sbp,nattr*np,MPI_DOUBLE_PRECISION,dstp,54,MPI_COMM_WORLD,reqs(4),ierr)
    call MPI_WAITALL(4,reqs,stat,ierr)
    if( nsd+rm+rp.gt.nsdmax ) call sd_alloc( 2*(nsd+rm+rp) )
    do n=1,rm
      nsd = nsd+1
      call unpack1(rbm(:,n),nsd)
    enddo
    do n=1,rp
      nsd = nsd+1
      call unpack1(rbp(:,n),nsd)
    enddo
    deallocate( sbm , sbp , rbm , rbp )
    end subroutine shift

    ! local (this process) cell index of SD n in direction dir
    integer function gidx(n,dir)
    integer, intent(in) :: n,dir
    if( dir.eq.1 )then
      gidx = floor(sd_x(n)/dxg)+1-ioffg
    else
      gidx = floor(sd_y(n)/dyg)+1-joffg
    endif
    end function gidx

    integer function lim(dir)
    integer, intent(in) :: dir
    if( dir.eq.1 )then
      lim = ni
    else
      lim = nj
    endif
    end function lim
#endif

  end subroutine sdm_exchange

!-----------------------------------------------------------------------
!  remove SDs flagged sd_cell < 0 (order kept)

  subroutine sd_compact
  implicit none
  integer :: n,m
  m = 0
  do n=1,nsd
    if( sd_cell(n).ge.0 )then
      m = m+1
      if( m.ne.n ) call copy1(n,m)
    endif
  enddo
  nsd = m
  end subroutine sd_compact

  subroutine copy1(n,m)
  implicit none
  integer, intent(in) :: n,m
  sd_id(m) = sd_id(n) ; sd_n(m) = sd_n(n) ; sd_nmono(m) = sd_nmono(n)
  sd_li(m) = sd_li(n) ; sd_cell(m) = sd_cell(n)
  sd_x(m) = sd_x(n) ; sd_y(m) = sd_y(n) ; sd_z(m) = sd_z(n) ; sd_r(m) = sd_r(n)
  sd_vz(m) = sd_vz(n) ; sd_re(m) = sd_re(n) ; sd_rp(m) = sd_rp(n) ; sd_rho(m) = sd_rho(n)
  sd_tf(m) = sd_tf(n) ; sd_mrime(m) = sd_mrime(n) ; sd_asl(:,m) = sd_asl(:,n)
  end subroutine copy1

  ! all attributes of SD n in one real(8) vector (integers bit for bit)
  subroutine pack1(n,b)
  implicit none
  integer, intent(in) :: n
  real(r8), intent(out), dimension(nattr) :: b
  b(1) = transfer(sd_id(n),1.0_r8)
  b(2) = transfer(sd_n(n),1.0_r8)
  b(3) = transfer(sd_nmono(n),1.0_r8)
  b(4) = real(sd_li(n),r8)
  b(5) = sd_x(n) ; b(6) = sd_y(n) ; b(7) = sd_z(n) ; b(8) = sd_r(n)
  b(9) = sd_re(n) ; b(10) = sd_rp(n) ; b(11) = sd_rho(n) ; b(12) = sd_tf(n)
  b(13) = sd_mrime(n) ; b(14) = sd_vz(n)
  b(15:14+nasl) = sd_asl(1:nasl,n)
  end subroutine pack1

  subroutine unpack1(b,n)
  implicit none
  real(r8), intent(in), dimension(nattr) :: b
  integer, intent(in) :: n
  sd_id(n) = transfer(b(1),1_i8)
  sd_n(n) = transfer(b(2),1_i8)
  sd_nmono(n) = transfer(b(3),1_i8)
  sd_li(n) = nint(b(4))
  sd_x(n) = b(5) ; sd_y(n) = b(6) ; sd_z(n) = b(7) ; sd_r(n) = b(8)
  sd_re(n) = b(9) ; sd_rp(n) = b(10) ; sd_rho(n) = b(11) ; sd_tf(n) = b(12)
  sd_mrime(n) = b(13) ; sd_vz(n) = b(14)
  sd_asl(1:nasl,n) = b(15:14+nasl)
  sd_cell(n) = 0
  end subroutine unpack1

!-----------------------------------------------------------------------
!  condensation / evaporation of liquid SDs (SCALE:  sdm_condevp;
!  implicit in r^2, Newton iterations);  dm:  liquid water gained per
!  cell (kg/m^3)

  subroutine sdm_condevp(dtevl,tt,pp,qv,dm)
  use input, only : ni,nj,nk
  implicit none
  real(r8), intent(in) :: dtevl
  real(r8), intent(in), dimension(ni,nj,nk) :: tt,pp,qv
  real(r8), intent(out), dimension(ni,nj,nk) :: dm
  integer, parameter :: itr_max = 25
  integer :: n,i,j,k,s,it,c
  real(r8) :: p_sd,t_sd,qv_sd,qvs_sd,es_sd,ss_sd,Fac_dd,Fac_kk,Rc,ivt_sd,dtivFdk
  real(r8) :: crd,rdi,a,a3,b,eq_a,eq_b,eq_c,new_rd,rd2,rd5,rd7,dterm1,dterm2,dterm3,dtmp
  real(r8) :: r0,dmc
  real(r8), allocatable, dimension(:) :: rold

  allocate( rold(max(1,nsd)) )
  !$acc parallel loop gang vector private(i,j,k,s,it,p_sd,t_sd,qv_sd,qvs_sd,es_sd,ss_sd,Fac_dd,Fac_kk, &
  !$acc   Rc,ivt_sd,dtivFdk,crd,rdi,a,a3,b,eq_a,eq_b,eq_c,new_rd,rd2,rd5,rd7,dterm1,dterm2,dterm3,dtmp)
  do n=1,nsd
    if( sd_li(n).ne.STAT_LIQ ) cycle
    call sd_ijk(sd_cell(n),i,j,k,ni,nj)
    if( k.lt.1 ) cycle
    p_sd  = pp(i,j,k)
    t_sd  = tt(i,j,k)
    qv_sd = qv(i,j,k)
    ivt_sd = 1.0_r8/t_sd
    qvs_sd = qsat_liq(t_sd,p_sd)
    es_sd = psat_liq(t_sd)
    ss_sd  = qv_sd/qvs_sd
    Fac_dd  = RLRv_D*t_sd/es_sd
    Fac_kk  = ( LatGas*ivt_sd - 1.0_r8 )*L_RL_K*ivt_sd
    dtivFdk = dtevl/( Fac_dd + Fac_kk )
    eq_a  = CurveF*ivt_sd
    eq_b = 0.0_r8
    do s=1,nasl
      eq_b = eq_b + sd_asl(s,n)*(aslion(s)/aslmw(s))
    enddo
    eq_b = eq_b*ASL_FF
    Rc    = sqrt(eq_b/eq_a)
    eq_c  = ss_sd - 1.0_r8
    a  = eq_a/eq_c
    b  = eq_b/eq_c
    a3 = a*a*a
    crd    = sd_r(n)
    new_rd = sd_r(n)
    if( ( ss_sd.gt.1.0_r8 ) .and. ( a3.lt.b*(27.0_r8/4.0_r8) ) )then
      new_rd = 1.0e-3_r8
    endif
    if( new_rd.lt.Rc ) new_rd = Rc
    rdi = new_rd
    do it=1,itr_max
      rd2 = rdi*rdi
      rd5 = rd2*rd2*rdi
      rd7 = rd5*rd2
      dterm1 = dtivFdk*( rd5*eq_c + (eq_b-eq_a*rd2)*rd2 )
      dterm2 = rd5*crd*crd
      dterm3 = rd5 - dtivFdk*( -3.0_r8*eq_b + eq_a*rd2 )
      dtmp = rd2 - ( rd7 - 2.0_r8*dterm1 - dterm2 )/dterm3
      if( dtmp.le.0.0_r8 ) dtmp = rdi*rdi*1.e-4_r8
      rdi = sqrt(dtmp)
    enddo
    rold(n) = sd_r(n)
    sd_r(n) = rdi
  enddo

  ! liquid water gained per cell, in cell order (SCALE:  sdm_sd2rhow
  ! before and after)
  dm = 0.0_r8
  do c=ni*nj+1,ncell
    call sd_ijk(c,i,j,k,ni,nj)
    dmc = 0.0_r8
    do n=cstart(c),cstart(c)+ccount(c)-1
      if( sd_li(n).ne.STAT_LIQ ) cycle
      r0 = rold(n)
      dmc = dmc + (sd_r(n)**3-r0**3)*real(sd_n(n),r8)
    enddo
    dm(i,j,k) = dmc*F_THRD*ONE_PI*rhow_mks/(dxg*dyg*dzc(k)*srgz(i,j))
  enddo
  deallocate( rold )

  end subroutine sdm_condevp

!-----------------------------------------------------------------------
!  freezing (immersion, homogeneous) and melting (SCALE:
!  sdm_meltfreeze);  dm:  ice gained per cell from liquid (kg/m^3)

  subroutine sdm_meltfreeze(tt,pp,qv,dm)
  use input, only : ni,nj,nk
  implicit none
  real(r8), intent(in), dimension(ni,nj,nk) :: tt,pp,qv
  real(r8), intent(out), dimension(ni,nj,nk) :: dm
  real(r8), parameter :: rwori_onethird = (rhow_mks/rhoi_mks)**(1.0_r8/3.0_r8)
  integer :: n,i,j,k,c
  real(r8) :: t_sd,p_sd,qv_sd,qvs_sd,dmc,mi

  dm = 0.0_r8
  do c=ni*nj+1,ncell
    call sd_ijk(c,i,j,k,ni,nj)
    t_sd  = tt(i,j,k)
    p_sd  = pp(i,j,k)
    qv_sd = qv(i,j,k)
    qvs_sd = qsat_liq(t_sd,p_sd)
    dmc = 0.0_r8
    do n=cstart(c),cstart(c)+ccount(c)-1
      if( (sd_li(n).eq.STAT_LIQ) .and. (t_sd.lt.(sd_tf(n)+t0)) .and. (qv_sd.ge.qvs_sd) )then
        sd_li(n)    = STAT_ICE
        sd_re(n)    = sd_r(n)*rwori_onethird
        sd_rp(n)    = sd_r(n)*rwori_onethird
        sd_rho(n)   = rhoi_mks
        sd_mrime(n) = 0.0_r8
        sd_nmono(n) = 1
        sd_r(n)     = 0.0_r8
        mi = F_THRD*ONE_PI*sd_re(n)**2*sd_rp(n)*sd_rho(n)
        dmc = dmc + mi*real(sd_n(n),r8)
      elseif( (sd_li(n).eq.STAT_ICE) .and. (t_sd.gt.t0) )then
        mi = F_THRD*ONE_PI*sd_re(n)**2*sd_rp(n)*sd_rho(n)
        dmc = dmc - mi*real(sd_n(n),r8)
        sd_li(n)    = STAT_LIQ
        sd_r(n)     = (sd_re(n)**2*sd_rp(n)*sd_rho(n)/rhow_mks)**(1.0_r8/3.0_r8)
        sd_rho(n)   = 0.0_r8
        sd_re(n)    = 0.0_r8
        sd_rp(n)    = 0.0_r8
        sd_mrime(n) = 0.0_r8
        sd_nmono(n) = 0
      endif
    enddo
    dm(i,j,k) = dmc/(dxg*dyg*dzc(k)*srgz(i,j))
  enddo

  end subroutine sdm_meltfreeze

!-----------------------------------------------------------------------
!  deposition / sublimation of ice SDs with habit (SCALE:  sdm_subldep);
!  dm:  ice gained per cell from vapor (kg/m^3)

  subroutine sdm_subldep(dtsbl,tt,pp,qv,rhom,dm)
  use input, only : ni,nj,nk
  implicit none
  real(r8), intent(in) :: dtsbl
  real(r8), intent(in), dimension(ni,nj,nk) :: tt,pp,qv,rhom
  real(r8), intent(out), dimension(ni,nj,nk) :: dm
  integer :: n,i,j,k,c
  real(r8) :: p_sd,t_sd,qv_sd,qvsi_sd,esi_sd,satri_sd,rhom_sd,dvisc_sd,barf,fratio,ssi
  real(r8) :: Fac_ice_dd_invrhoi,Fac_ice_kk_invrhoi,dtrhoiivFdk_ice,ivt_sd,capaci,ecent
  real(r8) :: qv_sd_max,satri_sd_max,ssi_max,sd_ra,sd_rc,sd_rho0,sd_tvel,sd_mass,sd_mass_two_thrd
  real(r8) :: sd_phi,sd_vol,sd_maxD,sd_mrime0,new_sd_vol,new_sd_ra,new_sd_rc,new_sd_rho,new_sd_mass
  real(r8) :: new_sd_mass_two_thrd,new_sd_mrime,delta_mass,delta_vol,delta_logvol,delta_logra
  real(r8) :: rho_dep,growth_ratio,growth_ratio_star,tdeg_sd,excess_vap_dens,n_ventX,n_re,n_sc
  real(r8) :: dmc

  dm = 0.0_r8
  do c=ni*nj+1,ncell
    call sd_ijk(c,i,j,k,ni,nj)
    dmc = 0.0_r8
    do n=cstart(c),cstart(c)+ccount(c)-1
      if( sd_li(n).ne.STAT_ICE ) cycle
      p_sd  = pp(i,j,k)
      t_sd  = tt(i,j,k)
      qv_sd = qv(i,j,k)
      rhom_sd = rhom(i,j,k)
      tdeg_sd = t_sd-t0
      sd_ra  = sd_re(n)
      sd_rc  = sd_rp(n)
      sd_rho0 = sd_rho(n)
      sd_mrime0 = sd_mrime(n)
      sd_tvel = sd_vz(n)
      sd_phi  = sd_rc/sd_ra
      sd_vol  = F_THRD*ONE_PI*sd_ra**2*sd_rc
      sd_mass = sd_vol*sd_rho0
      sd_maxD = 2.0_r8*max(sd_ra,sd_rc)
      growth_ratio = tdeg2growthratio(tdeg_sd)
      if( sd_maxD.lt.1.0e-5_r8 ) growth_ratio = 1.0_r8
      if( sd_phi.ge.1.001_r8 )then        ! prolate
        ecent = sqrt(1.0_r8 - 1.0_r8/(sd_phi**2))
        capaci = ecent*sd_rc/log((1.0_r8+ecent)*sd_phi)
      elseif( sd_phi.le.0.999_r8 )then    ! oblate
        ecent = sqrt(1.0_r8 - sd_phi**2)
        capaci = ecent*sd_ra/asin(ecent)
      else
        capaci = (2.0_r8*sd_ra+sd_rc)/3.0_r8
      endif
      if( tdeg_sd.ge.0.0_r8 )then
        dvisc_sd = ( 1.7180_r8 + 4.9e-3_r8*tdeg_sd )*1.e-5_r8
      else
        dvisc_sd = ( 1.718_r8 + 4.9e-3_r8*tdeg_sd - 1.2e-5_r8*tdeg_sd*tdeg_sd )*1.e-5_r8
      endif
      n_re = rhom_sd*sd_maxD*sd_tvel/dvisc_sd
      n_sc = dvisc_sd/rhom_sd/Diff_C
      n_ventX = n_sc**(1.0_r8/3.0_r8)*sqrt(n_re)
      qvsi_sd = qsat_ice(t_sd,p_sd)
      satri_sd = qv_sd/qvsi_sd
      ssi = satri_sd-1.0_r8
      ivt_sd = 1.0_r8/t_sd
      Fac_ice_kk_invrhoi = ( ivt_sd*LatHet_S/rvap - 1.0_r8 )*(LatHet_S/Heat_C)*ivt_sd
      esi_sd = psat_ice(t_sd)
      Fac_ice_dd_invrhoi = rvap/Diff_C*t_sd/esi_sd
      if( n_ventX.le.1.0_r8 )then
        barf = 1.0_r8 + 0.14_r8*n_ventX**2
      else
        barf = 0.86_r8 + 0.28_r8*n_ventX
      endif
      dtrhoiivFdk_ice = dtsbl/( Fac_ice_dd_invrhoi + Fac_ice_kk_invrhoi )
      sd_mass_two_thrd = sd_mass**(2.0_r8/3.0_r8)
      new_sd_mass_two_thrd = sd_mass_two_thrd  &
           + (2.0_r8/3.0_r8)*(sd_mass**(-1.0_r8/3.0_r8))*4.0_r8*ONE_PI*capaci*barf*dtrhoiivFdk_ice*ssi
      new_sd_mass_two_thrd = max(new_sd_mass_two_thrd,1.e-17_r8)
      new_sd_mass = new_sd_mass_two_thrd**(3.0_r8/2.0_r8)
      delta_mass = new_sd_mass-sd_mass
      if( delta_mass.gt.0.0_r8 )then     ! deposition
        if( (growth_ratio.lt.1.0_r8) .and. (sd_ra.lt.1.0e-4_r8) )then
          rho_dep = rhoi_mks
        else
          qv_sd_max = qsat_liq(t_sd,p_sd)
          satri_sd_max = qv_sd_max/qvsi_sd
          ssi_max = satri_sd_max-1.0_r8
          excess_vap_dens = 1000.0_r8*min(ssi,ssi_max)/( Fac_ice_dd_invrhoi + Fac_ice_kk_invrhoi )/Diff_C
          rho_dep = 0.91e3_r8*exp(-3.0_r8*max(excess_vap_dens-0.05_r8,0.0_r8)/growth_ratio)
        endif
      else                               ! sublimation
        rho_dep = sd_rho0
        growth_ratio = 1.0_r8
      endif
      delta_vol = delta_mass/rho_dep
      new_sd_vol = sd_vol+delta_vol
      new_sd_vol = max(new_sd_vol,new_sd_mass/rhoi_mks)
      delta_vol = new_sd_vol-sd_vol
      new_sd_rho = new_sd_mass/new_sd_vol
      if( n_ventX.le.1.0_r8 )then
        fratio = (1.0_r8 + 0.14_r8*n_ventX**2*sqrt(sd_rc/capaci))  &
               / (1.0_r8 + 0.14_r8*n_ventX**2*sqrt(sd_ra/capaci))
      else
        fratio = (0.86_r8 + 0.28_r8*n_ventX*sqrt(sd_rc/capaci))  &
               / (0.86_r8 + 0.28_r8*n_ventX*sqrt(sd_ra/capaci))
      endif
      growth_ratio_star = growth_ratio*fratio
      if( (delta_mass.gt.0.0_r8) .and. (sd_phi.gt.40.0_r8) )then
        growth_ratio_star = min(growth_ratio_star,1.0_r8)
      endif
      delta_logvol = log(new_sd_vol/sd_vol)
      delta_logra = delta_logvol/(growth_ratio_star+2.0_r8)
      new_sd_ra = sd_ra*exp(delta_logra)
      new_sd_rc = sd_rc*exp(growth_ratio_star*delta_logra)
      if( min(new_sd_ra,new_sd_rc).le.1.0e-6_r8 )then
        new_sd_rho = rhoi_mks
        new_sd_vol = new_sd_mass/new_sd_rho
        new_sd_ra = (new_sd_vol/F_THRD/ONE_PI)**(1.0_r8/3.0_r8)
        new_sd_rc = new_sd_ra
      endif
      if( min(new_sd_ra,new_sd_rc).le.1.0e-9_r8 )then
        new_sd_ra = 1.0e-9_r8
        new_sd_rc = 1.0e-9_r8
        new_sd_rho = rhoi_mks
      endif
      if( delta_mass.gt.0.0_r8 )then
        new_sd_mrime = sd_mrime0
      else
        new_sd_mrime = sd_mrime0*new_sd_mass/sd_mass
      endif
      sd_re(n)  = new_sd_ra
      sd_rp(n)  = new_sd_rc
      sd_rho(n) = new_sd_rho
      sd_mrime(n) = new_sd_mrime
      dmc = dmc + ( F_THRD*ONE_PI*new_sd_ra**2*new_sd_rc*new_sd_rho - sd_mass )*real(sd_n(n),r8)
    enddo
    dm(i,j,k) = dmc/(dxg*dyg*dzc(k)*srgz(i,j))
  enddo

  end subroutine sdm_subldep

  pure function tdeg2growthratio(tdeg) result(gr)
  implicit none
  real(r8), intent(in) :: tdeg
  real(r8) :: gr
  integer :: n
  n = min(max(nint(1.375_r8-4.0_r8*tdeg),1),121)
  gr = tb_habit(n)
  end function tdeg2growthratio

!-----------------------------------------------------------------------
!  collisions (SCALE:  sdm_coales_cold):  in each cell, the SDs are put
!  in random order and paired;  each pair collides sd_ncol times
!  (Monte Carlo);  dm:  ice gained per cell from liquid (riming)

  subroutine sdm_coales(dtcol,stepkey,tt,pp,qv,rhom,dm)
  use input, only : ni,nj,nk
  implicit none
  real(r8), intent(in) :: dtcol
  integer(i8), intent(in) :: stepkey
  real(r8), intent(in), dimension(ni,nj,nk) :: tt,pp,qv,rhom
  real(r8), intent(out), dimension(ni,nj,nk) :: dm
  real(r8), parameter :: lambda_mfp = 6.62e-8_r8
  real(r8), parameter :: para_Asc = 2.51_r8, para_Bsc = 0.800_r8, para_Csc = 0.550_r8
  integer, allocatable, dimension(:) :: perm
  real(r8), allocatable, dimension(:) :: pkey
  integer :: c,i,j,k,a,nc,m,mm,l,icptc,icptp,ipremium,sd_ncol,s,sd_li1,sd_li2
  integer(i8) :: sd_nmax,sd_n1,sd_n2,sd_nmono1,sd_nmono2
  real(r8) :: c_rate,ivvol,sd_r1,sd_r2,sumr,dvz,sd_vz1,sd_vz2,sd_re1,sd_re2,sd_rp1,sd_rp2
  real(r8) :: sd_rho1,sd_rho2,sd_eqr1,sd_eqr2,sd_maxD1,sd_maxD2,sd_rd,sd_t,sd_p,sd_qv,tdeg,sd_dvisc
  real(r8) :: size_ratio,nre,n_kn,C_sc,n_st,n_mixFr,sd_phi1,sd_phi2,rim_eff_plate,rim_eff_column
  real(r8) :: nre_column,sd_area_ce1,sd_area_ce2,var_k1,var_k2,sd_area1,sd_area2,frac,kk
  real(r8) :: sd_tf1,sd_tf2,sd_mrime1,sd_mrime2,sd_rk1
  real(r8) :: sd_asl1(2),sd_asl2(2),mice0,mice1,dmc
  real(r8) :: pk
  integer :: pn

  dm = 0.0_r8
  allocate( perm(64) , pkey(64) )

  DO c=ni*nj+1,ncell
    nc = ccount(c)
    if( nc.le.1 ) cycle
    a = cstart(c)
    call sd_ijk(c,i,j,k,ni,nj)
    if( nc.gt.size(perm) )then
      deallocate( perm , pkey )
      allocate( perm(2*nc) , pkey(2*nc) )
    endif
    ! CM1:  random order from counter-based keys (ties:  identity order)
    do m=1,nc
      perm(m) = a+m-1
      pkey(m) = urand(RN_PERM,sd_id(a+m-1),stepkey)
    enddo
    do m=2,nc
      pn = perm(m)
      pk = pkey(m)
      l = m-1
      do while( l.ge.1 )
        if( pkey(l).le.pk ) exit
        perm(l+1) = perm(l)
        pkey(l+1) = pkey(l)
        l = l-1
      enddo
      perm(l+1) = pn
      pkey(l+1) = pk
    enddo
    ivvol = 1.0_r8/(dxg*dyg*dzc(k)*srgz(i,j))
    sd_rd = rhom(i,j,k)
    sd_t  = tt(i,j,k)
    sd_p  = pp(i,j,k)
    sd_qv = qv(i,j,k)
    tdeg = sd_t-t0
    if( tdeg.ge.0.0_r8 )then
      sd_dvisc = ( 1.7180_r8 + 4.9e-3_r8*tdeg )*1.e-5_r8
    else
      sd_dvisc = ( 1.718_r8 + 4.9e-3_r8*tdeg - 1.2e-5_r8*tdeg*tdeg )*1.e-5_r8
    endif
    ipremium = nc-1+iand(nc,1)
    dmc = 0.0_r8

    DO mm=1,nc/2
      icptc = perm(2*mm-1)
      icptp = perm(2*mm)
      sd_li1 = sd_li(icptc)
      sd_li2 = sd_li(icptp)

      ! collision rate (SCALE's kernels)
      if( sd_li1.eq.STAT_LIQ .and. sd_li2.eq.STAT_LIQ )then
        sd_r1 = sd_r(icptc)
        sd_r2 = sd_r(icptp)
        if( sdm_colkrnl.eq.0 )then
          c_rate = 1500.0_r8*F_THRD*ONE_PI*( sd_r1*sd_r1*sd_r1 + sd_r2*sd_r2*sd_r2 )
        else
          if( sdm_colkrnl.eq.1 )then
            c_rate = coalescence_efficiency_long(sd_r1,sd_r2)
          elseif( sdm_colkrnl.eq.2 )then
            c_rate = coalescence_efficiency_davis_jonas_hall(sd_r1,sd_r2)
          else
            c_rate = 1.0_r8
          endif
          sumr = sd_r1+sd_r2
          dvz = abs( sd_vz(icptc)-sd_vz(icptp) )
          c_rate = c_rate*ONE_PI*(sumr*sumr)*dvz
        endif
      elseif( sd_li1.eq.STAT_LIQ .and. sd_li2.eq.STAT_ICE )then
        call rate_liq_ice(icptc,icptp,c_rate)
      elseif( sd_li1.eq.STAT_ICE .and. sd_li2.eq.STAT_LIQ )then
        call rate_liq_ice(icptp,icptc,c_rate)
      else
        sd_vz1 = sd_vz(icptc)
        sd_re1 = sd_re(icptc) ; sd_rp1 = sd_rp(icptc) ; sd_rho1 = sd_rho(icptc)
        sd_maxD1 = 2.0_r8*max(sd_re1,sd_rp1)
        sd_vz2 = sd_vz(icptp)
        sd_re2 = sd_re(icptp) ; sd_rp2 = sd_rp(icptp) ; sd_rho2 = sd_rho(icptp)
        sd_maxD2 = 2.0_r8*max(sd_re2,sd_rp2)
        c_rate = 0.1_r8
        dvz = abs( sd_vz2-sd_vz1 )
        var_k1 = exp( -var_k_coef*sd_rp1/sd_re1 )
        sd_area1 = ONE_PI*sd_re1*(sd_maxD1/2.0_r8)*(sd_rho1/rhoi_mks)**var_k1
        var_k2 = exp( -var_k_coef*sd_rp2/sd_re2 )
        sd_area2 = ONE_PI*sd_re2*(sd_maxD2/2.0_r8)*(sd_rho2/rhoi_mks)**var_k2
        c_rate = c_rate*(sqrt(sd_area1)+sqrt(sd_area2))**2*dvz
      endif
      c_rate = c_rate*dtcol*ivvol
      if( sdm_colbrwn.gt.0 ) c_rate = c_rate + brownian(icptc,icptp)*dtcol*ivvol

      sd_nmax = max( sd_n(icptc),sd_n(icptp) )
      c_rate = c_rate*real( sd_nmax*ipremium,r8 )

      ! number of collisions
      sd_ncol = int( c_rate )
      frac = c_rate-real( sd_ncol,r8 )
      if( urand(RN_COL,sd_id(icptc),stepkey).lt.frac ) sd_ncol = sd_ncol+1
      if( sd_ncol.le.0 ) cycle

      ! 1:  the SD with the larger multiplicity
      if( sd_n(icptc).gt.sd_n(icptp) )then
        call get12(icptc,icptp)
      else
        call get12(icptp,icptc)
      endif
      mice0 = 0.0_r8
      if( sd_li1.eq.STAT_ICE ) mice0 = mice0 + real(sd_n1,r8)*F_THRD*ONE_PI*sd_re1**2*sd_rp1*sd_rho1
      if( sd_li2.eq.STAT_ICE ) mice0 = mice0 + real(sd_n2,r8)*F_THRD*ONE_PI*sd_re2**2*sd_rp2*sd_rho2

      sd_ncol = int( min( int(sd_ncol,i8), sd_n1/sd_n2 ) )
      if( (sd_li1.eq.STAT_LIQ) .and. (sd_li2.eq.STAT_LIQ) )then
        sd_r2 = exp( O_THRD*log(sd_r1**3*real(sd_ncol,r8)+sd_r2**3) )
      elseif( ((sd_li1.eq.STAT_ICE) .and. (sd_li2.eq.STAT_LIQ)) .or.  &
              ((sd_li1.eq.STAT_LIQ) .and. (sd_li2.eq.STAT_ICE)) )then
        call sdm_outcome_riming(sd_ncol,sd_r1,sd_r2,sd_li1,sd_li2,sd_re1,sd_re2,sd_rp1,sd_rp2,  &
                                sd_rho1,sd_rho2,sd_vz1,sd_vz2,sd_mrime1,sd_mrime2,sd_nmono1,sd_nmono2,  &
                                sd_t,sd_rd,sd_p,sd_qv)
      else
        call sdm_outcome_aggregation_shima5_multi(sd_ncol,sd_re1,sd_re2,sd_rp1,sd_rp2,sd_rho1,sd_rho2)
        sd_nmono2 = sd_nmono2 + int(sd_ncol,i8)*sd_nmono1
        sd_mrime2 = sd_mrime2 + real(sd_ncol,r8)*sd_mrime1
      endif
      sd_tf2 = max(sd_tf1,sd_tf2)
      do s=1,nasl
        sd_asl2(s) = sd_asl2(s) + sd_asl1(s)*real(sd_ncol,r8)
      enddo
      if( sd_n1.gt.sd_n2*int(sd_ncol,i8) )then
        sd_n1 = sd_n1 - sd_n2*int(sd_ncol,i8)
      else
        sd_n1 = sd_n2/2
        sd_n2 = sd_n2 - sd_n1
        if( (sd_li1.eq.STAT_LIQ) .and. (sd_li2.eq.STAT_LIQ) )then
          sd_r1 = sd_r2
          sd_li1 = sd_li2
        else
          sd_rho1 = sd_rho2
          sd_re1 = sd_re2
          sd_rp1 = sd_rp2
          sd_li1 = sd_li2
          sd_mrime1 = sd_mrime2
          sd_nmono1 = sd_nmono2
          if( sd_li2.eq.STAT_ICE ) sd_r1 = 0.0_r8
        endif
        sd_tf1 = sd_tf2
        do s=1,nasl
          sd_asl1(s) = sd_asl2(s)
        enddo
      endif
      ! a liquid SD that became ice:  its liquid radius is gone
      if( sd_li2.eq.STAT_ICE ) sd_r2 = 0.0_r8
      mice1 = 0.0_r8
      if( sd_li1.eq.STAT_ICE ) mice1 = mice1 + real(sd_n1,r8)*F_THRD*ONE_PI*sd_re1**2*sd_rp1*sd_rho1
      if( sd_li2.eq.STAT_ICE ) mice1 = mice1 + real(sd_n2,r8)*F_THRD*ONE_PI*sd_re2**2*sd_rp2*sd_rho2
      dmc = dmc + (mice1-mice0)

      if( sd_n(icptc).gt.sd_n(icptp) )then
        call put12(icptc,icptp)
      else
        call put12(icptp,icptc)
      endif
    ENDDO
    dm(i,j,k) = dmc*ivvol
  ENDDO

  deallocate( perm , pkey )

  ! SDs with n = 0 are dropped
  call sdm_sort(.false.)

  contains

    ! drop (l) - ice (m) collision rate
    subroutine rate_liq_ice(l,m,rate)
    integer, intent(in) :: l,m
    real(r8), intent(out) :: rate
    real(r8) :: vz1,r1,vz2,re2,rp2,rho2,eqr2,maxD2
    vz1 = sd_vz(l)
    r1  = sd_r(l)
    vz2 = sd_vz(m)
    re2 = sd_re(m)
    rp2 = sd_rp(m)
    rho2 = sd_rho(m)
    eqr2 = (re2**2*rp2)**(O_THRD)
    maxD2 = 2.0_r8*max(re2,rp2)
    if( vz1.gt.vz2 )then                  ! collector is the drop
      size_ratio = eqr2/r1
      nre = sd_rd*(2.0_r8*r1)*vz1/sd_dvisc
      n_kn = lambda_mfp/(2.0_r8*eqr2)
      C_sc = 1.0_r8 + n_kn*(para_Asc + para_Bsc*exp(-para_Csc/n_kn) )
      n_st = size_ratio**2*rho2*nre*C_sc/(9.0_r8*sd_rd)
      rate = riming_efficiency_beard_grover_1974(size_ratio,nre,n_st)
      dvz = abs( vz1-vz2 )
      rate = rate*ONE_PI*(r1+re2)*(r1+max(re2,rp2))*dvz
    else                                  ! collector is the ice
      size_ratio = r1/eqr2
      nre = sd_rd*maxD2*vz2/sd_dvisc
      n_mixFr = (vz2-vz1)*vz1/((maxD2/2.0_r8)*grav_mks)
      rate = riming_efficiency_beard_grover_1974(size_ratio,nre,n_mixFr)
      sd_phi2 = rp2/re2
      if( sd_phi2.lt.1.0_r8 )then         ! oblate
        rim_eff_plate = riming_efficiency_erfani_mitchell_2017_plate(nre,n_mixFr)
        rate = sd_phi2*rate + (1.0_r8-sd_phi2)*rim_eff_plate
      else                                ! prolate
        nre_column = sd_rd*(2.0_r8*re2)*vz2/sd_dvisc
        rim_eff_column = riming_efficiency_erfani_mitchell_2017_column(nre_column,n_mixFr)
        rate = (1.0_r8/sd_phi2)*rate + (1.0_r8-(1.0_r8/sd_phi2))*rim_eff_column
      endif
      dvz = abs( vz1-vz2 )
      sd_area_ce2 = ONE_PI*re2*max(re2,rp2)
      var_k2 = exp( -var_k_coef*sd_phi2 )
      sd_area2 = sd_area_ce2*(rho2/rhoi_mks)**var_k2
      rate = rate*( (ONE_PI*(r1+re2)*(r1+max(re2,rp2))) - (sd_area_ce2-sd_area2) )*dvz
    endif
    end subroutine rate_liq_ice

    ! Brownian coagulation kernel (SCALE, sdm_colbrwn > 0)
    real(r8) function brownian(l,m)
    integer, intent(in) :: l,m
    real(r8) :: rw1,rw2,tm1,tm2,tv1,tv2,v1,v2,m1,m2,dia1,dia2,vis,lmd,dtmp,cc1,cc2,d1,d2,c1,c2
    real(r8) :: lmd1,lmd2,g1,g2,sumdia,sumd,sumc,sumg,rho1,rho2
    integer :: s
    if( sd_li(l).eq.STAT_LIQ )then
      rw1 = sd_r(l) ; rho1 = rhow_mks
    else
      rw1 = (sd_re(l)**2*sd_rp(l))**(1.0_r8/3.0_r8) ; rho1 = sd_rho(l)
    endif
    if( sd_li(m).eq.STAT_LIQ )then
      rw2 = sd_r(m) ; rho2 = rhow_mks
    else
      rw2 = (sd_re(m)**2*sd_rp(m))**(1.0_r8/3.0_r8) ; rho2 = sd_rho(m)
    endif
    tm1 = 0.0_r8 ; tm2 = 0.0_r8 ; tv1 = 0.0_r8 ; tv2 = 0.0_r8
    do s=1,nasl
      tm1 = tm1 + sd_asl(s,l)
      tm2 = tm2 + sd_asl(s,m)
      tv1 = tv1 + sd_asl(s,l)/aslrho(s)
      tv2 = tv2 + sd_asl(s,m)/aslrho(s)
    enddo
    tm1 = tm1*1.e-3_r8
    tm2 = tm2*1.e-3_r8
    dtmp = ONE_PI*F_THRD
    v1 = tv1 + dtmp*(rw1*rw1*rw1)
    v2 = tv2 + dtmp*(rw2*rw2*rw2)
    ! CM1:  SCALE uses sdi%rho for liquid SDs too (zero);  here water density
    m1 = tm1 + dtmp*(rw1*rw1*rw1)*rho1
    m2 = tm2 + dtmp*(rw2*rw2*rw2)*rho2
    dia1 = (6.0_r8*v1/ONE_PI)**O_THRD
    dia2 = (6.0_r8*v2/ONE_PI)**O_THRD
    if( tdeg.ge.0.0_r8 )then
      vis = ( 1.7180_r8 + 4.9e-3_r8*tdeg )*1.e-5_r8
    else
      vis = ( 1.7180_r8 + 4.9e-3_r8*tdeg - 1.2e-5_r8*tdeg*tdeg )*1.e-5_r8
    endif
    dtmp = sqrt(8.0_r8*mass_air*1.e-3_r8/(ONE_PI*rgas*sd_t))
    lmd = (2.0_r8*vis)/(sd_p*dtmp)
    dtmp = 1.2570_r8 + 0.40_r8*exp(-0.550_r8*dia1/lmd)
    cc1 = 1.0_r8 + (2.0_r8*lmd*dtmp)/(dia1)
    dtmp = 1.2570_r8 + 0.40_r8*exp(-0.550_r8*dia2/lmd)
    cc2 = 1.0_r8 + (2.0_r8*lmd*dtmp)/(dia2)
    dtmp = (boltz*sd_t)/(3.0_r8*ONE_PI*vis)
    d1 = dtmp*(cc1/dia1)
    d2 = dtmp*(cc2/dia2)
    dtmp = (8.0_r8*boltz*sd_t)/ONE_PI
    c1 = sqrt(dtmp/m1)
    c2 = sqrt(dtmp/m2)
    dtmp = 8.0_r8/ONE_PI
    lmd1 = dtmp*(d1/c1)
    lmd2 = dtmp*(d2/c2)
    dtmp = (dia1+lmd1)**3 - (dia1*dia1+lmd1*lmd1)**1.50_r8
    g1 = dtmp/(3.0_r8*dia1*lmd1) - dia1
    dtmp = (dia2+lmd2)**3 - (dia2*dia2+lmd2*lmd2)**1.50_r8
    g2 = dtmp/(3.0_r8*dia2*lmd2) - dia2
    sumdia = dia1+dia2
    sumd   = d1+d2
    sumc   = sqrt( c1*c1 + c2*c2 )
    sumg   = sqrt( g1*g1 + g2*g2 )
    dtmp = sumdia/(sumdia+2.0_r8*sumg) + (8.0_r8*sumd)/(sumdia*sumc)
    brownian = 2.0_r8*ONE_PI*sumdia*sumd/dtmp
    end function brownian

    subroutine get12(l1,l2)
    integer, intent(in) :: l1,l2
    sd_n1 = sd_n(l1) ; sd_r1 = sd_r(l1) ; sd_li1 = sd_li(l1)
    sd_re1 = sd_re(l1) ; sd_rp1 = sd_rp(l1) ; sd_rho1 = sd_rho(l1) ; sd_tf1 = sd_tf(l1)
    sd_mrime1 = sd_mrime(l1) ; sd_nmono1 = sd_nmono(l1) ; sd_vz1 = sd_vz(l1)
    sd_asl1(1:nasl) = sd_asl(1:nasl,l1)
    sd_n2 = sd_n(l2) ; sd_r2 = sd_r(l2) ; sd_li2 = sd_li(l2)
    sd_re2 = sd_re(l2) ; sd_rp2 = sd_rp(l2) ; sd_rho2 = sd_rho(l2) ; sd_tf2 = sd_tf(l2)
    sd_mrime2 = sd_mrime(l2) ; sd_nmono2 = sd_nmono(l2) ; sd_vz2 = sd_vz(l2)
    sd_asl2(1:nasl) = sd_asl(1:nasl,l2)
    end subroutine get12

    subroutine put12(l1,l2)
    integer, intent(in) :: l1,l2
    sd_n(l1) = sd_n1 ; sd_r(l1) = sd_r1 ; sd_li(l1) = sd_li1
    sd_re(l1) = sd_re1 ; sd_rp(l1) = sd_rp1 ; sd_rho(l1) = sd_rho1 ; sd_tf(l1) = sd_tf1
    sd_mrime(l1) = sd_mrime1 ; sd_nmono(l1) = sd_nmono1
    sd_asl(1:nasl,l1) = sd_asl1(1:nasl)
    sd_n(l2) = sd_n2 ; sd_r(l2) = sd_r2 ; sd_li(l2) = sd_li2
    sd_re(l2) = sd_re2 ; sd_rp(l2) = sd_rp2 ; sd_rho(l2) = sd_rho2 ; sd_tf(l2) = sd_tf2
    sd_mrime(l2) = sd_mrime2 ; sd_nmono(l2) = sd_nmono2
    sd_asl(1:nasl,l2) = sd_asl2(1:nasl)
    end subroutine put12

  end subroutine sdm_coales

!-----------------------------------------------------------------------
!  outcomes and efficiencies (SCALE:  sdm_coalescence_cold.f90)

  subroutine sdm_outcome_riming(sd_ncol,sd_r1,sd_r2,sd_li1,sd_li2,sd_re1,sd_re2,sd_rp1,sd_rp2,  &
                                sd_rho1,sd_rho2,sd_vz1,sd_vz2,sd_mrime1,sd_mrime2,sd_nmono1,sd_nmono2,  &
                                sd_t,sd_rd,sd_p,sd_qv)
  implicit none
  integer, intent(in) :: sd_ncol
  real(r8), intent(in) :: sd_r1,sd_r2,sd_re1,sd_rp1,sd_rho1,sd_vz1,sd_vz2,sd_mrime1
  real(r8), intent(inout) :: sd_re2,sd_rp2,sd_rho2,sd_mrime2
  integer(i8), intent(in) :: sd_nmono1
  integer(i8), intent(inout) :: sd_nmono2
  integer, intent(in) :: sd_li1
  integer, intent(inout) :: sd_li2
  real(r8), intent(in) :: sd_t,sd_rd,sd_p,sd_qv
  real(r8) :: sd_m2_tmp,sd_re2_tmp,sd_rp2_tmp,sd_rho2_tmp,sd_v2_tmp,sd_mrime2_tmp,rho_rime
  integer :: sd_li2_tmp
  integer(i8) :: sd_nmono2_tmp
  real(r8) :: ncol
  ncol = real(sd_ncol,r8)
  if( (sd_li1.eq.STAT_ICE) .and. (sd_li2.eq.STAT_LIQ) )then
    if( sd_r2.gt.max(sd_re1,sd_rp1) )then   ! droplet is larger than ice
      sd_m2_tmp = F_THRD*ONE_PI*(sd_re1**2*sd_rp1*sd_rho1*ncol + sd_r2**3*rhow_mks)
      sd_rho2_tmp = rhoi_mks
      sd_re2_tmp = (sd_m2_tmp/sd_rho2_tmp/(F_THRD*ONE_PI))**(1.0_r8/3.0_r8)
      sd_rp2_tmp = sd_re2_tmp
      sd_li2_tmp = STAT_ICE
      sd_mrime2_tmp = sd_mrime1*ncol + F_THRD*ONE_PI*(sd_r2**3*rhow_mks)
      sd_nmono2_tmp = sd_nmono1*int(sd_ncol,i8)
    else                                    ! ice is larger than droplet
      rho_rime = sdm_rho_riming_heymsfield_pflaum_1985(sd_r2,sd_re1,sd_rp1,sd_vz2,sd_vz1,sd_t,sd_rd,sd_p,sd_qv)
      if( (0.8_r8*sd_re1.gt.sd_rp1) .or. ((1.25_r8*sd_re1.gt.sd_rp1) .and. (sd_rp1.ge.sd_re1)) )then
        sd_m2_tmp = F_THRD*ONE_PI*(sd_re1**2*sd_rp1*sd_rho1*ncol + sd_r2**3*rhow_mks)
        sd_v2_tmp = F_THRD*ONE_PI*(sd_re1**2*sd_rp1*ncol + sd_r2**3*(rhow_mks/rho_rime))
        sd_re2_tmp = max(sd_re1,sd_r2*(rhow_mks/rho_rime)**O_THRD)
        sd_rho2_tmp = sd_m2_tmp/sd_v2_tmp
        sd_rp2_tmp = sd_v2_tmp/F_THRD/ONE_PI/(sd_re2_tmp**2)
      else
        sd_m2_tmp = F_THRD*ONE_PI*(sd_re1**2*sd_rp1*sd_rho1*ncol + sd_r2**3*rhow_mks)
        sd_v2_tmp = F_THRD*ONE_PI*(sd_re1**2*sd_rp1*ncol + sd_r2**3*(rhow_mks/rho_rime))
        sd_rp2_tmp = max(sd_rp1,sd_r2*(rhow_mks/rho_rime)**O_THRD)
        sd_rho2_tmp = sd_m2_tmp/sd_v2_tmp
        sd_re2_tmp = sqrt(sd_v2_tmp/F_THRD/ONE_PI/sd_rp2_tmp)
      endif
      sd_li2_tmp = STAT_ICE
      sd_mrime2_tmp = sd_mrime1*ncol + F_THRD*ONE_PI*(sd_r2**3*rhow_mks)
      sd_nmono2_tmp = sd_nmono1*int(sd_ncol,i8)
    endif
  else                                      ! (sd_li1 liquid, sd_li2 ice)
    if( sd_r1.gt.max(sd_re2,sd_rp2) )then   ! droplet is larger than ice
      sd_m2_tmp = F_THRD*ONE_PI*(sd_r1**3*rhow_mks*ncol + sd_re2**2*sd_rp2*sd_rho2)
      sd_rho2_tmp = rhoi_mks
      sd_re2_tmp = (sd_m2_tmp/sd_rho2_tmp/(F_THRD*ONE_PI))**(1.0_r8/3.0_r8)
      sd_rp2_tmp = sd_re2_tmp
      sd_li2_tmp = STAT_ICE
      sd_mrime2_tmp = F_THRD*ONE_PI*(sd_r1**3*rhow_mks)*ncol + sd_mrime2
      sd_nmono2_tmp = sd_nmono2
    else                                    ! ice is larger than droplet
      rho_rime = sdm_rho_riming_heymsfield_pflaum_1985(sd_r1,sd_re2,sd_rp2,sd_vz1,sd_vz2,sd_t,sd_rd,sd_p,sd_qv)
      if( (0.8_r8*sd_re2.gt.sd_rp2) .or. ((1.25_r8*sd_re2.gt.sd_rp2) .and. (sd_rp2.ge.sd_re2)) )then
        sd_m2_tmp = F_THRD*ONE_PI*(sd_r1**3*rhow_mks*ncol + sd_re2**2*sd_rp2*sd_rho2)
        sd_v2_tmp = F_THRD*ONE_PI*(sd_r1**3*(rhow_mks/rho_rime)*ncol + sd_re2**2*sd_rp2)
        sd_re2_tmp = max(sd_re2,sd_r1*((rhow_mks/rho_rime)*ncol)**O_THRD)
        sd_rho2_tmp = sd_m2_tmp/sd_v2_tmp
        sd_rp2_tmp = sd_v2_tmp/F_THRD/ONE_PI/(sd_re2_tmp**2)
      else
        sd_m2_tmp = F_THRD*ONE_PI*(sd_r1**3*rhow_mks*ncol + sd_re2**2*sd_rp2*sd_rho2)
        sd_v2_tmp = F_THRD*ONE_PI*(sd_r1**3*(rhow_mks/rho_rime)*ncol + sd_re2**2*sd_rp2)
        sd_rp2_tmp = max(sd_rp2,sd_r1*((rhow_mks/rho_rime)*ncol)**O_THRD)
        sd_rho2_tmp = sd_m2_tmp/sd_v2_tmp
        sd_re2_tmp = sqrt(sd_v2_tmp/F_THRD/ONE_PI/sd_rp2_tmp)
      endif
      sd_li2_tmp = STAT_ICE
      sd_mrime2_tmp = F_THRD*ONE_PI*(sd_r1**3*rhow_mks)*ncol + sd_mrime2
      sd_nmono2_tmp = sd_nmono2
    endif
  endif
  sd_li2  = sd_li2_tmp
  sd_re2  = sd_re2_tmp
  sd_rp2  = sd_rp2_tmp
  sd_rho2 = sd_rho2_tmp
  sd_mrime2 = sd_mrime2_tmp
  sd_nmono2 = sd_nmono2_tmp
  end subroutine sdm_outcome_riming

  subroutine sdm_outcome_aggregation_shima5_multi(sd_ncol,sd_re1,sd_re2,sd_rp1,sd_rp2,sd_rho1,sd_rho2)
  implicit none
  integer, intent(in) :: sd_ncol
  real(r8), intent(in) :: sd_re1,sd_rp1,sd_rho1
  real(r8), intent(inout) :: sd_re2,sd_rp2,sd_rho2
  real(r8), parameter :: rhoi_min = 10.0_r8
  real(r8) :: sd_rho_ave,sd_re_new,sd_rp_new,sd_rho_new,sd_v_new,sd_m_new
  real(r8) :: sd_v_new_min,sd_re_new_min,sd_re_new_max,sd_rp_new_min,sd_rp_new_max,ncol
  ncol = real(sd_ncol,r8)
  sd_m_new  = F_THRD*ONE_PI*(sd_re1**2*sd_rp1*sd_rho1*ncol + sd_re2**2*sd_rp2*sd_rho2)
  sd_v_new_min = F_THRD*ONE_PI*(sd_re1**2*sd_rp1*ncol + sd_re2**2*sd_rp2)
  sd_rho_ave = sd_m_new/sd_v_new_min
  if( max(sd_re1,sd_rp1).gt.max(sd_re2,sd_rp2) )then    ! ice1 is bigger
    if( sd_re1.gt.sd_rp1 )then                          ! oblate collector
      sd_re_new = sd_re1
      sd_rp_new_min = sd_v_new_min/(F_THRD*ONE_PI*sd_re_new**2)
      sd_rp_new_max = sd_rp1*ncol + min(sd_re2,sd_rp2)
      sd_rp_new = (rhoi_mks-rhoi_min)/( (rhoi_mks-sd_rho_ave)/sd_rp_new_min + (sd_rho_ave-rhoi_min)/sd_rp_new_max )
      sd_v_new   = F_THRD*ONE_PI*(sd_re_new**2*sd_rp_new)
      sd_rho_new = sd_m_new/sd_v_new
    else                                                ! prolate collector
      sd_rp_new = sd_rp1
      sd_re_new_min = sqrt(sd_v_new_min/(F_THRD*ONE_PI*sd_rp_new))
      sd_re_new_max = sqrt(max(sd_re1,sd_re2,sd_rp2)*(sd_re1*ncol + min(sd_re2,sd_rp2)))
      sd_re_new = sqrt((rhoi_mks-rhoi_min)/( (rhoi_mks-sd_rho_ave)/sd_re_new_min**2  &
                                           + (sd_rho_ave-rhoi_min)/sd_re_new_max**2 ))
      sd_v_new   = F_THRD*ONE_PI*(sd_re_new**2*sd_rp_new)
      sd_rho_new = sd_m_new/sd_v_new
    endif
  else                                                  ! ice2 is bigger
    if( sd_re2.gt.sd_rp2 )then
      sd_re_new = sd_re2
      sd_rp_new_min = sd_v_new_min/(F_THRD*ONE_PI*sd_re_new**2)
      sd_rp_new_max = sd_rp2 + min(sd_re1,sd_rp1)*ncol
      sd_rp_new = (rhoi_mks-rhoi_min)/( (rhoi_mks-sd_rho_ave)/sd_rp_new_min + (sd_rho_ave-rhoi_min)/sd_rp_new_max )
      sd_v_new   = F_THRD*ONE_PI*(sd_re_new**2*sd_rp_new)
      sd_rho_new = sd_m_new/sd_v_new
    else
      sd_rp_new = sd_rp2
      sd_re_new_min = sqrt(sd_v_new_min/(F_THRD*ONE_PI*sd_rp_new))
      sd_re_new_max = sqrt(max(sd_re2,sd_re1,sd_rp1)*(sd_re2 + min(sd_re1,sd_rp1)*ncol))
      sd_re_new = sqrt((rhoi_mks-rhoi_min)/( (rhoi_mks-sd_rho_ave)/sd_re_new_min**2  &
                                           + (sd_rho_ave-rhoi_min)/sd_re_new_max**2 ))
      sd_v_new   = F_THRD*ONE_PI*(sd_re_new**2*sd_rp_new)
      sd_rho_new = sd_m_new/sd_v_new
    endif
  endif
  sd_re2  = sd_re_new
  sd_rp2  = sd_rp_new
  sd_rho2 = sd_rho_new
  end subroutine sdm_outcome_aggregation_shima5_multi

  pure function coalescence_efficiency_long(sd_r1,sd_r2) result(c_eff)
  implicit none
  real(r8), intent(in) :: sd_r1,sd_r2
  real(r8) :: c_eff,r_large,r_small
  r_large = max( sd_r1,sd_r2 )
  r_small = min( sd_r1,sd_r2 )
  if( r_large.le.5.e-5_r8 )then
    c_eff = 4.5e+8_r8*( r_large*r_large )*( 1.0_r8 - 3.e-6_r8/(max(3.01e-6_r8,r_small)) )
  else
    c_eff = 1.0_r8
  endif
  end function coalescence_efficiency_long

  function coalescence_efficiency_davis_jonas_hall(sd_r1_org,sd_r2_org) result(c_eff)
  implicit none
  real(r8), intent(in) :: sd_r1_org,sd_r2_org
  real(r8) :: c_eff,sd_r1,sd_r2,rq,ek,p,q
  integer :: irr,iqq,n
  sd_r1 = max( sd_r1_org,sd_r2_org )
  sd_r2 = min( sd_r1_org,sd_r2_org )
  rq    = sd_r2/sd_r1
  sd_r1 = sd_r1*m2micro
  sd_r2 = sd_r2*m2micro
  irr = 16
  do n=1,15
    if( sd_r1.le.r0col(n) )then
      irr = n
      exit
    endif
  enddo
  iqq = 21
  do n=2,20
    if( rq.le.ratcol(n) )then
      iqq = n
      exit
    endif
  enddo
  if( irr.ge.16 )then
    q  = (rq-ratcol(iqq-1))/(ratcol(iqq)-ratcol(iqq-1))
    ek = (1.0_r8-q)*ecoll(15,iqq-1) + q*ecoll(15,iqq)
    c_eff = min( ek,1.0_r8 )
  elseif( irr.ge.2 )then
    p = (sd_r1-r0col(irr-1))/(r0col(irr)-r0col(irr-1))
    q = (rq-ratcol(iqq-1))/(ratcol(iqq)-ratcol(iqq-1))
    c_eff = (1.0_r8-p)*(1.0_r8-q)*ecoll(irr-1,iqq-1) + p*(1.0_r8-q)*ecoll(irr,iqq-1)  &
          + q*(1.0_r8-p)*ecoll(irr-1,iqq) + p*q*ecoll(irr,iqq)
  else
    q = (rq-ratcol(iqq-1))/(ratcol(iqq)-ratcol(iqq-1))
    c_eff = (1.0_r8-q)*ecoll(1,iqq-1) + q*ecoll(1,iqq)
  endif
  end function coalescence_efficiency_davis_jonas_hall

  pure function riming_efficiency_beard_grover_1974(p,nre,n_mixFr) result(E_rime)
  implicit none
  real(r8), intent(in) :: p,nre,n_mixFr
  real(r8) :: E_rime
  real(r8), parameter :: A0 = -0.1007_r8, A1 = -0.358_r8, A2 = 0.0261_r8
  real(r8), parameter :: B0 = 0.1465_r8, B1 = 1.302_r8, B2 = -0.607_r8, B3 = 0.293_r8
  real(r8) :: G,F,K0,H,yc0,z
  if( nre.gt.400.0_r8 )then
    K0 = 0.21_r8
  else
    F = log(nre)
    G = A0 + A1*F + A2*F**2
    K0 = exp(G)
  endif
  z = log(n_mixFr/K0)
  H = max(B0 + B1*z + B2*z**2 + B3*z**3,0.0_r8)
  yc0 = (2.0_r8/ONE_PI)*atan(H)
  E_rime = (yc0+p)**2/(1.0_r8+p)**2
  end function riming_efficiency_beard_grover_1974

  pure function riming_efficiency_erfani_mitchell_2017_plate(nre,n_mixFr) result(E_rime)
  implicit none
  real(r8), intent(in) :: nre,n_mixFr
  real(r8) :: E_rime,nre_lmtd,n_mixFr_lmtd,K_thres,K_crit,E_rime1,E_rime2
  if( nre.lt.1.0_r8 )then
    E_rime = 0.0_r8
    return
  endif
  nre_lmtd = min(nre,120.0_r8)
  n_mixFr_lmtd = min(n_mixFr,35.0_r8)
  K_thres = -5.07e-10_r8*nre_lmtd**5 + 1.73e-7_r8*nre_lmtd**4 - 2.17e-5_r8*nre_lmtd**3  &
            + 0.0013_r8*nre_lmtd**2 - 0.037_r8*nre_lmtd + 0.8355_r8
  if( nre_lmtd.le.10.0_r8 )then
    K_crit = 1.250_r8*nre_lmtd**(-0.350_r8)
  elseif( nre_lmtd.le.40.0_r8 )then
    K_crit = 1.072_r8*nre_lmtd**(-0.301_r8)
  else
    K_crit = 0.356_r8*nre_lmtd**(-0.003_r8)
  endif
  if( n_mixFr_lmtd.le.0.35_r8 )then
    E_rime = 0.787_r8*n_mixFr_lmtd**(0.988_r8)*max(0.263_r8*log(nre_lmtd)-0.264_r8,0.0_r8)
  elseif( n_mixFr_lmtd.le.K_thres )then
    E_rime = (0.7475_r8*log10(n_mixFr_lmtd)+0.620_r8)*max(0.263_r8*log(nre_lmtd)-0.264_r8,0.0_r8)
  else
    E_rime1 = (0.7475_r8*log10(K_thres)+0.620_r8)*max(0.263_r8*log(nre_lmtd)-0.264_r8,0.0_r8)
    E_rime2 = sqrt( max(1.0_r8-(log10(n_mixFr_lmtd/K_crit)-sqrt(5.0_r8))**2/5.0_r8,0.0_r8) )
    E_rime = max(E_rime1,E_rime2)
  endif
  end function riming_efficiency_erfani_mitchell_2017_plate

  pure function riming_efficiency_erfani_mitchell_2017_column(nre,n_mixFr) result(E_rime)
  implicit none
  real(r8), intent(in) :: nre,n_mixFr
  real(r8) :: E_rime,nre_lmtd,n_mixFr_lmtd,K_thres,K_crit,para_r
  if( nre.lt.0.2_r8 )then
    E_rime = 0.0_r8
    return
  endif
  nre_lmtd = min(nre,20.0_r8)
  n_mixFr_lmtd = min(n_mixFr,20.0_r8)
  if( nre_lmtd.le.2.0_r8 )then
    K_thres = 0.0251_r8*nre_lmtd**2 - 0.0144_r8*nre_lmtd + 0.811_r8
  else
    K_thres = -0.0003_r8*nre_lmtd**3 + 0.0124_r8*nre_lmtd**2 - 0.1634_r8*nre_lmtd + 1.0075_r8
  endif
  if( nre_lmtd.le.1.7_r8 )then
    para_r = 0.7422_r8*nre_lmtd**(0.2111_r8)
    K_crit = 0.7797_r8*nre_lmtd**(-0.009_r8)
  else
    para_r = 0.8025_r8*nre_lmtd**(0.0604_r8)
    K_crit = 1.0916_r8*nre_lmtd**(-0.635_r8)
  endif
  if( n_mixFr_lmtd.le.K_thres )then
    if( nre_lmtd.le.3.0_r8 )then
      E_rime = 0.787_r8*n_mixFr_lmtd**(0.988_r8)*(-0.0121_r8*nre_lmtd**2 + 0.1297_r8*nre_lmtd + 0.0598_r8)
    else
      E_rime = 0.787_r8*n_mixFr_lmtd**(0.988_r8)*(-0.0005_r8*nre_lmtd**2 + 0.1028_r8*nre_lmtd + 0.0359_r8)
    endif
  else
    E_rime = para_r*sqrt( max(1.0_r8-(log10(n_mixFr_lmtd/K_crit)-sqrt(3.5_r8))**2/3.5_r8,0.0_r8) )
  endif
  end function riming_efficiency_erfani_mitchell_2017_column

  function sdm_rho_riming_heymsfield_pflaum_1985(sd_r,sd_re,sd_rp,sd_vz_drop,sd_vz_ice,sd_t,sd_rd,sd_p,sd_qv) result(rho_rime)
  implicit none
  real(r8), intent(in) :: sd_r,sd_re,sd_rp,sd_vz_drop,sd_vz_ice,sd_t,sd_rd,sd_p,sd_qv
  real(r8) :: rho_rime
  real(r8) :: drop_radi_um,impact_vel,temp_icesfc,ratio_impact_vel,tdeg,sd_dvisc,sd_maxD_ice
  real(r8) :: sd_eqr_ice,var_Y,n_re,n_st
  drop_radi_um = sd_r*1.0e6_r8
  tdeg = sd_t-t0
  if( tdeg.ge.0.0_r8 )then
    sd_dvisc = ( 1.7180_r8 + 4.9e-3_r8*tdeg )*1.e-5_r8
  else
    sd_dvisc = ( 1.718_r8 + 4.9e-3_r8*tdeg - 1.2e-5_r8*tdeg*tdeg )*1.e-5_r8
  endif
  sd_maxD_ice = 2.0_r8*max(sd_re,sd_rp)
  n_re = sd_rd*sd_maxD_ice*sd_vz_ice/sd_dvisc
  sd_eqr_ice = (sd_re**2*sd_rp)**(O_THRD)
  n_st = 2.0_r8*sd_vz_ice*sd_r**2*rhow_mks/(9.0_r8*sd_dvisc*sd_eqr_ice)
  ratio_impact_vel = impact_velocity_rasmussen_heymsfield_1985(n_re,n_st)
  impact_vel = abs( sd_vz_ice-sd_vz_drop )*ratio_impact_vel
  temp_icesfc = ice_surface_temperature(sd_t,sd_p,sd_qv) - t0
  temp_icesfc = min(temp_icesfc,-0.01_r8)
  var_Y = -drop_radi_um*impact_vel/temp_icesfc
  if( (temp_icesfc.le.-5.0_r8) .or. (var_Y.lt.1.6_r8) )then
    rho_rime = 0.30_r8*var_Y**0.44_r8
  else
    var_Y = min(var_Y,3.5_r8)
    rho_rime = exp( -0.03115_r8 - 1.7030_r8*var_Y + 0.9116_r8*var_Y**2 - 0.1224_r8*var_Y**3 )
  endif
  rho_rime = max(rho_rime,0.1_r8)
  rho_rime = min(rho_rime,0.91_r8)
  rho_rime = rho_rime*1.0e3_r8
  end function sdm_rho_riming_heymsfield_pflaum_1985

  pure function impact_velocity_rasmussen_heymsfield_1985(n_re,n_st) result(ratio_impact_vel)
  implicit none
  real(r8), intent(in) :: n_re,n_st
  real(r8) :: ratio_impact_vel,var_w
  var_w = log10(n_st)
  if( n_re.lt.(10.0_r8+30.0_r8)*0.5_r8 )then
    if( n_st.lt.0.4_r8 )then
      ratio_impact_vel = 0.0_r8
    elseif( n_st.lt.10.0_r8 )then
      ratio_impact_vel = 0.1701_r8 + 0.7246_r8*var_w + 0.2257_r8*var_w**2 - 1.13_r8*var_w**3 + 0.5756_r8*var_w**4
    else
      ratio_impact_vel = 0.57_r8
    endif
  elseif( n_re.lt.(30.0_r8+100.0_r8)*0.5_r8 )then
    if( n_st.lt.0.1_r8 )then
      ratio_impact_vel = 0.0_r8
    elseif( n_st.lt.10.0_r8 )then
      ratio_impact_vel = 0.2927_r8 + 0.5085_r8*var_w - 0.03453_r8*var_w**2 - 0.2184_r8*var_w**3 + 0.03595_r8*var_w**4
    else
      ratio_impact_vel = 0.59_r8
    endif
  elseif( n_re.lt.(100.0_r8+300.0_r8)*0.5_r8 )then
    if( n_st.lt.0.1_r8 )then
      ratio_impact_vel = 0.0_r8
    elseif( n_st.lt.10.0_r8 )then
      ratio_impact_vel = 0.3272_r8 + 0.4907_r8*var_w - 0.09452_r8*var_w**2 - 0.1906_r8*var_w**3 + 0.07105_r8*var_w**4
    else
      ratio_impact_vel = 0.61_r8
    endif
  else
    if( n_st.lt.0.1_r8 )then
      ratio_impact_vel = 0.0_r8
    elseif( n_st.lt.10.0_r8 )then
      ratio_impact_vel = 0.356_r8 + 0.4738_r8*var_w - 0.1233_r8*var_w**2 - 0.1618_r8*var_w**3 + 0.08087_r8*var_w**4
    else
      ratio_impact_vel = 0.63_r8
    endif
  endif
  ratio_impact_vel = max(ratio_impact_vel,0.0_r8)
  end function impact_velocity_rasmussen_heymsfield_1985

  pure function ice_surface_temperature(t_sd,p_sd,qv_sd) result(temp_icesfc)
  implicit none
  real(r8), intent(in) :: t_sd,p_sd,qv_sd
  real(r8) :: temp_icesfc,qvsi_sd,esi_sd,satri_sd,ssi,Fac_ice_dd_invrhoi,Fac_ice_kk_invrhoi,ivt_sd
  real(r8) :: delta_rho,delta_temp
  qvsi_sd = qsat_ice(t_sd,p_sd)
  satri_sd = qv_sd/qvsi_sd
  ssi = satri_sd-1.0_r8
  ivt_sd = 1.0_r8/t_sd
  Fac_ice_kk_invrhoi = ( ivt_sd*LatHet_S/rvap - 1.0_r8 )*(LatHet_S/Heat_C)*ivt_sd
  esi_sd = psat_ice(t_sd)
  Fac_ice_dd_invrhoi = rvap/Diff_C*t_sd/esi_sd
  delta_rho  = ssi/( Fac_ice_dd_invrhoi + Fac_ice_kk_invrhoi )/Diff_C
  delta_temp = (LatHet_S*Diff_C/Heat_C)*delta_rho
  temp_icesfc = t_sd + delta_temp
  end function ice_surface_temperature

!-----------------------------------------------------------------------
!  qc, qr, qi, qs, qg from the SDs (SCALE:  sdm_sd2qcqr, sdm_sd2qiqsqg)

  subroutine sdm_sd2q(rho,q3d)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,numq
  implicit none
  real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: rho
  real, intent(inout), dimension(ib:ie,jb:je,kb:ke,numq) :: q3d
  integer :: c,i,j,k,n
  real(r8) :: qc,qr,qi,qs,qg,m,vol
  do c=ni*nj+1,ncell
    call sd_ijk(c,i,j,k,ni,nj)
    qc = 0.0_r8 ; qr = 0.0_r8 ; qi = 0.0_r8 ; qs = 0.0_r8 ; qg = 0.0_r8
    do n=cstart(c),cstart(c)+ccount(c)-1
      if( sd_li(n).eq.STAT_LIQ )then
        m = F_THRD*ONE_PI*sd_r(n)**3*rhow_mks*real(sd_n(n),r8)
        if( sd_r(n).lt.sdm_rqc2qr )then
          qc = qc+m
        else
          qr = qr+m
        endif
      else
        m = F_THRD*ONE_PI*sd_re(n)**2*sd_rp(n)*sd_rho(n)
        if( m*0.3_r8.lt.sd_mrime(n) )then
          qg = qg+m*real(sd_n(n),r8)
        elseif( sd_nmono(n).gt.10 )then
          qs = qs+m*real(sd_n(n),r8)
        else
          qi = qi+m*real(sd_n(n),r8)
        endif
      endif
    enddo
    vol = dxg*dyg*dzc(k)*srgz(i,j)*rho(i,j,k)
    q3d(i,j,k,2) = qc/vol
    q3d(i,j,k,3) = qr/vol
    q3d(i,j,k,4) = qi/vol
    q3d(i,j,k,5) = qs/vol
    q3d(i,j,k,6) = qg/vol
  enddo
  end subroutine sdm_sd2q

!-----------------------------------------------------------------------
!  reflectivity from the SDs (Rayleigh;  ice as melted spheres times
!  0.224), dBZ

  subroutine sdm_dbz(dbz)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,ibdq,iedq,jbdq,jedq,kbdq,kedq
  implicit none
  real, intent(inout), dimension(ibdq:iedq,jbdq:jedq,kbdq:kedq) :: dbz
  integer :: c,i,j,k,n
  real(r8) :: z,d,m
  do c=ni*nj+1,ncell
    call sd_ijk(c,i,j,k,ni,nj)
    z = 0.0_r8
    do n=cstart(c),cstart(c)+ccount(c)-1
      if( sd_li(n).eq.STAT_LIQ )then
        d = 2.0e3_r8*sd_r(n)                                ! mm
        z = z + real(sd_n(n),r8)*d**6
      else
        m = F_THRD*ONE_PI*sd_re(n)**2*sd_rp(n)*sd_rho(n)
        d = 1.0e3_r8*(6.0_r8*m/(ONE_PI*rhow_mks))**O_THRD   ! melted, mm
        z = z + 0.224_r8*real(sd_n(n),r8)*d**6
      endif
    enddo
    z = z/(dxg*dyg*dzc(k)*srgz(i,j))                                 ! mm^6/m^3
    dbz(i,j,k) = max(-30.0_r8,10.0_r8*log10(max(z,1.0e-10_r8)))
  enddo
  end subroutine sdm_dbz

!-----------------------------------------------------------------------
!  restart file:  every SD, written by process 0 (cm1rst_sdm_XXXXXX.dat)

  subroutine sdm_restart_write(rstnum)
  use input, only : myid,numprocs
#ifdef MPI
  use mpi
#endif
  implicit none
  integer, intent(in) :: rstnum
  real(r8), allocatable, dimension(:,:) :: b,ball
  integer, allocatable, dimension(:) :: counts,displs
  integer :: n,ierr,ntot
  character(len=40) :: fname

  allocate( b(nattr,max(1,nsd)) )
  do n=1,nsd
    call pack1(n,b(:,n))
  enddo
#ifdef MPI
  allocate( counts(numprocs) , displs(numprocs) )
  call MPI_GATHER(nattr*nsd,1,MPI_INTEGER,counts,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  if( myid.eq.0 )then
    displs(1) = 0
    do n=2,numprocs
      displs(n) = displs(n-1)+counts(n-1)
    enddo
    ntot = (displs(numprocs)+counts(numprocs))/nattr
  else
    ntot = 0
  endif
  allocate( ball(nattr,max(1,ntot)) )
  call MPI_GATHERV(b,nattr*nsd,MPI_DOUBLE_PRECISION,ball,counts,displs,MPI_DOUBLE_PRECISION,  &
                   0,MPI_COMM_WORLD,ierr)
#else
  ntot = nsd
  allocate( ball(nattr,max(1,ntot)) )
  ball(:,1:ntot) = b(:,1:ntot)
#endif
  if( myid.eq.0 )then
    fname = 'cm1rst_sdm_XXXXXX.dat'
    write(fname(12:17),'(i6.6)') rstnum
    open(unit=53,file=fname,form='unformatted',access='stream',status='replace')
    write(53) nattr,nasl,ntot
    if( ntot.gt.0 ) write(53) ball(:,1:ntot)
    close(unit=53)
    print *,'  SDM:  wrote ',ntot,' super-droplets to ',trim(fname)
  endif
  deallocate( b , ball )
#ifdef MPI
  deallocate( counts , displs )
#endif
  end subroutine sdm_restart_write

  subroutine sdm_restart_read(rstnum)
  use input, only : myid,ni,nj
#ifdef MPI
  use mpi
#endif
  implicit none
  integer, intent(in) :: rstnum
  real(r8), allocatable, dimension(:,:) :: ball
  integer :: n,ierr,ntot,na,nas,ig,jg,i,j
  character(len=40) :: fname
  logical :: there

  fname = 'cm1rst_sdm_XXXXXX.dat'
  write(fname(12:17),'(i6.6)') rstnum
  if( myid.eq.0 )then
    inquire(file=fname,exist=there)
    if( .not. there )then
      print *,'  SDM:  cannot find ',trim(fname)
      call stopcm1
    endif
    open(unit=53,file=fname,form='unformatted',access='stream',status='old')
    read(53) na,nas,ntot
    if( na.ne.nattr .or. nas.ne.nasl )then
      print *,'  SDM:  ',trim(fname),' was written with other aerosol settings (sdm_aslset) '
      call stopcm1
    endif
  endif
#ifdef MPI
  call MPI_BCAST(ntot,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
#endif
  allocate( ball(nattr,max(1,ntot)) )
  if( myid.eq.0 )then
    if( ntot.gt.0 ) read(53) ball(:,1:ntot)
    close(unit=53)
  endif
#ifdef MPI
  call MPI_BCAST(ball,nattr*max(1,ntot),MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
#endif
  ! keep this process's SDs
  nsd = 0
  do n=1,ntot
    ig = floor(ball(5,n)/dxg)+1
    jg = floor(ball(6,n)/dyg)+1
    i = ig-ioffg
    j = jg-joffg
    if( i.ge.1 .and. i.le.ni .and. j.ge.1 .and. j.le.nj )then
      if( nsd+1.gt.nsdmax ) call sd_alloc(2*(nsd+1))
      nsd = nsd+1
      call unpack1(ball(:,n),nsd)
    endif
  enddo
  deallocate( ball )
  call sdm_sort(.false.)
  if( myid.eq.0 ) print *,'  SDM:  read ',ntot,' super-droplets from ',trim(fname)
  end subroutine sdm_restart_read

!-----------------------------------------------------------------------

  subroutine sdm_tables
  implicit none
  r0col = (/ 6.0_r8, 8.0_r8, 10.0_r8, 15.0_r8, 20.0_r8, 25.0_r8, 30.0_r8, 40.0_r8, 50.0_r8, 60.0_r8,  &
             70.0_r8, 100.0_r8, 150.0_r8, 200.0_r8, 300.0_r8 /)
  ratcol = (/ 0.00_r8, 0.050_r8, 0.10_r8, 0.150_r8, 0.20_r8, 0.250_r8, 0.30_r8, 0.350_r8, 0.40_r8,  &
              0.450_r8, 0.50_r8, 0.550_r8, 0.60_r8, 0.650_r8, 0.70_r8, 0.750_r8, 0.80_r8, 0.850_r8,  &
              0.90_r8, 0.950_r8, 1.00_r8 /)
  ecoll = reshape( (/                                                                         &
   0.0010_r8,0.0010_r8,0.0010_r8,0.0010_r8,0.0010_r8,0.0010_r8,0.0010_r8,0.0010_r8,0.0010_r8,0.0010_r8, &
   0.0010_r8,0.0010_r8,0.0010_r8,0.0010_r8,0.0010_r8,0.0030_r8,0.0030_r8,0.0030_r8,0.0040_r8,0.0050_r8, &
   0.0050_r8,0.0050_r8,0.0100_r8,0.1000_r8,0.0500_r8,0.2000_r8,0.5000_r8,0.7700_r8,0.8700_r8,0.9700_r8, &
   0.0070_r8,0.0070_r8,0.0070_r8,0.0080_r8,0.0090_r8,0.0100_r8,0.0100_r8,0.0700_r8,0.4000_r8,0.4300_r8, &
   0.5800_r8,0.7900_r8,0.9300_r8,0.9600_r8,1.0000_r8,0.0090_r8,0.0090_r8,0.0090_r8,0.0120_r8,0.0150_r8, &
   0.0100_r8,0.0200_r8,0.2800_r8,0.6000_r8,0.6400_r8,0.7500_r8,0.9100_r8,0.9700_r8,0.9800_r8,1.0000_r8, &
   0.0140_r8,0.0140_r8,0.0140_r8,0.0150_r8,0.0160_r8,0.0300_r8,0.0600_r8,0.5000_r8,0.7000_r8,0.7700_r8, &
   0.8400_r8,0.9500_r8,0.9700_r8,1.0000_r8,1.0000_r8,0.0170_r8,0.0170_r8,0.0170_r8,0.0200_r8,0.0220_r8, &
   0.0600_r8,0.1000_r8,0.6200_r8,0.7800_r8,0.8400_r8,0.8800_r8,0.9500_r8,1.0000_r8,1.0000_r8,1.0000_r8, &
   0.0300_r8,0.0300_r8,0.0240_r8,0.0220_r8,0.0320_r8,0.0620_r8,0.2000_r8,0.6800_r8,0.8300_r8,0.8700_r8, &
   0.9000_r8,0.9500_r8,1.0000_r8,1.0000_r8,1.0000_r8,0.0250_r8,0.0250_r8,0.0250_r8,0.0360_r8,0.0430_r8, &
   0.1300_r8,0.2700_r8,0.7400_r8,0.8600_r8,0.8900_r8,0.9200_r8,1.0000_r8,1.0000_r8,1.0000_r8,1.0000_r8, &
   0.0270_r8,0.0270_r8,0.0270_r8,0.0400_r8,0.0520_r8,0.2000_r8,0.4000_r8,0.7800_r8,0.8800_r8,0.9000_r8, &
   0.9400_r8,1.0000_r8,1.0000_r8,1.0000_r8,1.0000_r8,0.0300_r8,0.0300_r8,0.0300_r8,0.0470_r8,0.0640_r8, &
   0.2500_r8,0.5000_r8,0.8000_r8,0.9000_r8,0.9100_r8,0.9500_r8,1.0000_r8,1.0000_r8,1.0000_r8,1.0000_r8, &
   0.0400_r8,0.0400_r8,0.0330_r8,0.0370_r8,0.0680_r8,0.2400_r8,0.5500_r8,0.8000_r8,0.9000_r8,0.9100_r8, &
   0.9500_r8,1.0000_r8,1.0000_r8,1.0000_r8,1.0000_r8,0.0350_r8,0.0350_r8,0.0350_r8,0.0550_r8,0.0790_r8, &
   0.2900_r8,0.5800_r8,0.8000_r8,0.9000_r8,0.9100_r8,0.9500_r8,1.0000_r8,1.0000_r8,1.0000_r8,1.0000_r8, &
   0.0370_r8,0.0370_r8,0.0370_r8,0.0620_r8,0.0820_r8,0.2900_r8,0.5900_r8,0.7800_r8,0.9000_r8,0.9100_r8, &
   0.9500_r8,1.0000_r8,1.0000_r8,1.0000_r8,1.0000_r8,0.0370_r8,0.0370_r8,0.0370_r8,0.0600_r8,0.0800_r8, &
   0.2900_r8,0.5800_r8,0.7700_r8,0.8900_r8,0.9100_r8,0.9500_r8,1.0000_r8,1.0000_r8,1.0000_r8,1.0000_r8, &
   0.0370_r8,0.0370_r8,0.0370_r8,0.0410_r8,0.0750_r8,0.2500_r8,0.5400_r8,0.7600_r8,0.8800_r8,0.9200_r8, &
   0.9500_r8,1.0000_r8,1.0000_r8,1.0000_r8,1.0000_r8,0.0370_r8,0.0370_r8,0.0370_r8,0.0520_r8,0.0670_r8, &
   0.2500_r8,0.5100_r8,0.7700_r8,0.8800_r8,0.9300_r8,0.9700_r8,1.0000_r8,1.0000_r8,1.0000_r8,1.0000_r8, &
   0.0370_r8,0.0370_r8,0.0370_r8,0.0470_r8,0.0570_r8,0.2500_r8,0.4900_r8,0.7700_r8,0.8900_r8,0.9500_r8, &
   1.0000_r8,1.0000_r8,1.0000_r8,1.0000_r8,1.0000_r8,0.0360_r8,0.0360_r8,0.0360_r8,0.0420_r8,0.0480_r8, &
   0.2300_r8,0.4700_r8,0.7800_r8,0.9200_r8,1.0000_r8,1.0200_r8,1.0200_r8,1.0200_r8,1.0200_r8,1.0200_r8, &
   0.0400_r8,0.0400_r8,0.0350_r8,0.0330_r8,0.0400_r8,0.1120_r8,0.4500_r8,0.7900_r8,1.0100_r8,1.0300_r8, &
   1.0400_r8,1.0400_r8,1.0400_r8,1.0400_r8,1.0400_r8,0.0330_r8,0.0330_r8,0.0330_r8,0.0330_r8,0.0330_r8, &
   0.1190_r8,0.4700_r8,0.9500_r8,1.3000_r8,1.7000_r8,2.3000_r8,2.3000_r8,2.3000_r8,2.3000_r8,2.3000_r8, &
   0.0270_r8,0.0270_r8,0.0270_r8,0.0270_r8,0.0270_r8,0.1250_r8,0.5200_r8,1.4000_r8,2.3000_r8,3.0000_r8, &
   4.0000_r8,4.0000_r8,4.0000_r8,4.0000_r8,4.0000_r8 /) , (/ 15,21 /) )
  tb_habit = (/                                                                            &
   1.000000e+00_r8, 9.799412e-01_r8, 9.600636e-01_r8, 9.399397e-01_r8, 9.200258e-01_r8,      &
   9.001191e-01_r8, 8.800351e-01_r8, 8.570378e-01_r8, 8.340652e-01_r8, 8.109611e-01_r8,      &
   7.830689e-01_r8, 7.550922e-01_r8, 7.030723e-01_r8, 5.370318e-01_r8, 4.677351e-01_r8,      &
   5.248075e-01_r8, 6.309573e-01_r8, 8.128305e-01_r8, 1.096478e+00_r8, 1.479108e+00_r8,      &
   1.905461e+00_r8, 2.089296e+00_r8, 2.290868e+00_r8, 2.398833e+00_r8, 2.454709e+00_r8,      &
   2.426610e+00_r8, 2.371374e+00_r8, 2.290868e+00_r8, 2.137962e+00_r8, 1.995262e+00_r8,      &
   1.862087e+00_r8, 1.737801e+00_r8, 1.621810e+00_r8, 1.513561e+00_r8, 1.396368e+00_r8,      &
   1.288250e+00_r8, 1.188502e+00_r8, 1.096478e+00_r8, 1.000000e+00_r8, 9.225714e-01_r8,      &
   8.511380e-01_r8, 7.852356e-01_r8, 7.244360e-01_r8, 6.683439e-01_r8, 6.165950e-01_r8,      &
   5.754399e-01_r8, 5.370318e-01_r8, 5.011872e-01_r8, 4.677351e-01_r8, 4.365158e-01_r8,      &
   4.073803e-01_r8, 3.801894e-01_r8, 3.548134e-01_r8, 3.311311e-01_r8, 3.162278e-01_r8,      &
   3.019952e-01_r8, 2.917427e-01_r8, 2.851018e-01_r8, 2.818383e-01_r8, 2.786121e-01_r8,      &
   2.754229e-01_r8, 2.786121e-01_r8, 2.818383e-01_r8, 2.851018e-01_r8, 2.917427e-01_r8,      &
   2.985383e-01_r8, 3.090295e-01_r8, 3.198895e-01_r8, 3.311311e-01_r8, 3.467369e-01_r8,      &
   3.672823e-01_r8, 3.935501e-01_r8, 4.265795e-01_r8, 4.570882e-01_r8, 4.897788e-01_r8,      &
   5.248075e-01_r8, 5.623413e-01_r8, 6.095369e-01_r8, 6.606934e-01_r8, 7.161434e-01_r8,      &
   7.852356e-01_r8, 8.609938e-01_r8, 9.549926e-01_r8, 1.047129e+00_r8, 1.148154e+00_r8,      &
   1.258925e+00_r8, 1.380384e+00_r8, 1.496236e+00_r8, 1.603245e+00_r8, 1.698244e+00_r8,      &
   1.778279e+00_r8, 1.840772e+00_r8, 1.883649e+00_r8, 1.905461e+00_r8, 1.905461e+00_r8,      &
   1.883649e+00_r8, 1.862087e+00_r8, 1.840772e+00_r8, 1.798871e+00_r8, 1.737801e+00_r8,      &
   1.698244e+00_r8, 1.640590e+00_r8, 1.584893e+00_r8, 1.549173e+00_r8, 1.513910e+00_r8,      &
   1.476046e+00_r8, 1.452112e+00_r8, 1.428894e+00_r8, 1.412863e+00_r8, 1.393157e+00_r8,      &
   1.376892e+00_r8, 1.361131e+00_r8, 1.348963e+00_r8, 1.336903e+00_r8, 1.327089e+00_r8,      &
   1.317953e+00_r8, 1.308881e+00_r8, 1.302867e+00_r8, 1.293898e+00_r8, 1.287953e+00_r8,      &
   1.279087e+00_r8 /)
  end subroutine sdm_tables

  end module sdm_cm1
