!-----------------------------------------------------------------------
!
!  ib7_module:  buildings that move with the ground (ib_init = 7)
!
!  Rectangular buildings (boxes) from a text file (ib_buildings_file,
!  &building_params), fixed to the ground.  With imove = 1 the ground
!  moves at (-umove,-vmove) in the model frame, and so do the buildings;
!  with imove = 0 they are stationary.  Their position is found from the
!  domain location (domainlocx/y, saved in restart files), so restarts
!  need nothing extra.  (Ported, and rewritten, from the moving-building
!  immersed boundary of cm1r21.1.lqgtortbleibm.)
!
!  Method:  volume penalization (Brinkman):  the whole domain is fluid,
!  and inside the buildings the velocity is set to that of the ground
!  (u,v,w) = (-umove,-vmove,0), after every acoustic step.  Because the
!  inside of a building moves rigidly it is divergence free, so no mass
!  source is needed (the old code added one, which counted the
!  displacement twice).  Fluxes through walls follow from the velocity
!  (no flux across a wall relative to the wall), so the flux-blocking
!  arrays of ib_init = 1..6 (bndy/kbdy/hflx*) are not used.
!
!  Mask a (0..1) at each u, v, w point = (normal factor) x (tangential
!  coverages) x (gate):
!    - normal factor:  1 if the point is inside the box or on its wall
!      (in the direction of that velocity component), decreasing
!      linearly to 0 one grid cell outside the wall;
!    - tangential coverages:  the fraction of the point's control-volume
!      face covered by the box in each of the other two directions.
!  For a box whose walls lie on grid faces this gives exactly 0 or 1, and
!  sets the same velocity points as zero_out_uv/zero_out_w do for the
!  static obstacles;  as a box moves, the mask changes continuously with
!  its position, so walls do not jump from one grid line to the next
!  (ib_smooth = 1).  ib_smooth = 0 uses a sharp mask (point inside or
!  not), for comparison.
!
!  A point with mask a is relaxed toward a target by the fraction a per
!  large time step:  u-target is multiplied by (1-a)**(dts/dt) every
!  acoustic step (a = 1:  set exactly).  The target is the ground
!  velocity, except for a point just outside a wall in the direction of
!  its component (u at walls normal to x, v ... y, w at roofs), whose
!  target is interpolated linearly between the wall (ground velocity) and
!  the next point further out (direct forcing, Fadlun et al. 2000,
!  Balaras 2004;  from the velocity at the start of the step):  the
!  effective wall sits where the wall is, between grid points.  (Tested against a porous-
!  screen resistance a/(1-a)*|u-ug|/dn and blend fractions a**q, q = 0.5,
!  1.5, 2:  this gave the smallest pressure oscillations as a building
!  crosses grid lines.)
!
!  Pressure inside buildings:  relaxed toward the neighbour average every
!  acoustic step (ib7_ptarget, ib7_press), so cells uncovered behind a
!  moving building do not release the pressure they had at its front.
!
!  Cut cells (ib_smooth = 2, psolver = 2 or 7):  u, v, w are the velocities
!  of the air on the open part of each face;  only faces covered
!  completely are set to the ground velocity (and points just outside a
!  wall get the interpolated target above, by the normal factor).  The
!  flux through a face is (1-c)*u + c*ub (c:  covered part of the face,
!  ub:  building velocity), in the pressure equation (continuity), the
!  advection of scalars (small-step averages) and of momentum.  For a
!  cell cut by a moving wall the covered parts of its faces carry the
!  volume the wall sweeps, so the air in the cell is neither created nor
!  destroyed as the wall moves through it (Seo and Mittal 2011, JCP 230,
!  7347).  The masks are recomputed for every acoustic step, at the
!  building's position at that time:  with masks fixed for a large step
!  the covered fractions would change in jumps between steps, and each
!  jump drives a pressure pulse.  Pressure is relaxed only in cells
!  inside a building completely.  A stationary building whose walls lie
!  on grid faces gives the same result as ib_smooth = 1.
!
!  Wall drag (side_cd, top_cd, as for ib_init = 1..6) acts on the
!  velocity components parallel to each wall, with the velocity RELATIVE
!  TO THE BUILDING, at the first grid points outside the wall (a hat
!  function of the distance from the wall that sums to one over the grid
!  points, so the total drag does not jump as a wall moves);  implicit in
!  time.  Subgrid TKE inside buildings is removed by the mask at w points.
!
!  With the thin-boundary-layer model (dotlm), TLM columns under a
!  building are relaxed toward the ground velocity by the mask at the
!  lowest model level (ib7_mu, ib7_mv;  in tlm_step).
!
!  Gate (eddy recycling of the tornado chamber, recycle_circ = 1):
!  buildings act only inside radius R of (centerx,centery), fading in
!  linearly over ib_ramp_width;  R = ib_max_radius, or, when that is 0,
!  10 m inside the smaller of the two recycling rings (no gate without
!  recycling).
!
!  Damage (ib_damage = 1, 2):  buildings are destroyed progressively, in
!  the damage states of Wienhoff (2021, M.S. thesis, Univ. of Illinois,
!  sec. 4.4, Table 4.2, Fig. 4.13) for one- and two-family residences
!  (EF-scale DI 2):  DOD 0-5 intact;  DOD 6 roof removed, the four
!  exterior walls stand and the air enters the building;  DOD 7-8 two
!  adjacent walls removed (ib_dod7_walls);  DOD 9+ everything removed.
!  Each building is a list of boxes ("parts", ib7_parts):  intact, the
!  body plus the roof (a stepped gable above the eave height, or a flat
!  roof one grid level thick);  damaged, walls ib_wall_thick thick.  The
!  wind of a building is the ground-relative horizontal wind at its roof
!  height on a ring half a grid length outside its walls (in the
!  building's frame), instantaneous or averaged over ib_dmg_tavg (3-s
!  gust).  ib_damage = 1:  DOD 6, 7, 9 when the largest wind so far
!  reaches the thresholds of Table 4.2 (LB, EXP or UB:  ib_dmg_bound) or
!  ib_dmg_vthr.  ib_damage = 2:  fragility curves (Lombardo et al. 2023,
!  JAMC 62, 781;  Roueche et al. 2017):  P(DOD >= d | V) lognormal, with
!  median ib_frag_med(d) and dispersion ib_frag_beta(d);  each building
!  draws one uniform number q at the start and has the largest d with
!  P(DOD >= d | Vmax) >= q (Vmax:  its largest wind so far), which is the
!  DOD drawn from the relative probabilities of Lombardo et al., and
!  grows with Vmax;  DOD 9 becomes DOD 10 with probability ib_frag_p10.
!  The samples are reduced to processor 0, which decides and broadcasts
!  the states (no dependence on the processor count);  the state is in
!  cm1rst_XXXXXX_ib7.dat for restarts, and changes are listed in
!  ib7_damage.txt.
!
!  Restrictions:  no terrain, no axisymmetric grid, buildings must not
!  overlap.
!
!-----------------------------------------------------------------------

  module ib7_module

  implicit none

  private
  public :: ib_buildings_file,ib_smooth,ib_max_radius,ib_ramp_width,     &
            ib7_params_read,ib7_params_print,ib7_setup,ib7_update,         &
            ib7_force_uv,ib7_force_w,ib7_drag,ib7_tke,ib7_frac_s,ib7_mu,ib7_mv, &
            ib7_ptarget,ib7_press,ib7_mix,ib7_unmix,ib7_mixflux,ib7_substep,   &
            ib7_damage,ib7_rst_write

  character(len=256) :: ib_buildings_file = 'buildings.dat'
  integer :: ib_smooth     = 2         ! 2 = cut cells, 1 = smooth mask, 0 = sharp
  real    :: ib_max_radius = 0.0       ! gate radius (m);  0 = automatic
  real    :: ib_ramp_width = 100.0     ! gate ramp (m)

  ! damage (see the header)
  integer :: ib_damage     = 0         ! 0 none, 1 thresholds, 2 fragility curves
  integer :: ib_dmg_wind   = 2         ! 1 instantaneous wind, 2 average over ib_dmg_tavg
  real    :: ib_dmg_tavg   = 3.0       ! averaging time (s)
  integer :: ib_dmg_bound  = 2         ! thresholds of Table 4.2:  1 LB, 2 EXP, 3 UB
  real    :: ib_dmg_vthr(3) = 0.0      ! own thresholds for DOD 6, 7, 9 (m/s;  > 0 replaces)
  real    :: ib_frag_med(9)  = 0.0     ! fragility:  median wind (m/s) of DOD >= 1..9 (0:  default)
  real    :: ib_frag_beta(9) = 0.0     !             lognormal dispersion (0:  default)
  ! defaults:  Roueche, Lombardo and Prevatt (2015, 12th Int. Conf. on
  ! Applications of Statistics and Probability in Civil Engineering,
  ! Table 1;  Joplin 2011, DI 2):  ln of the median wind in mph, and beta
  real, parameter, dimension(9) :: frag_lnmph = (/ 4.32,4.47,4.58,4.72,4.81,4.81,5.01,5.12,5.25 /)
  real, parameter, dimension(9) :: frag_beta0 = (/ 0.18,0.23,0.23,0.22,0.21,0.21,0.23,0.24,0.26 /)
  ! EF-scale DI 2 thresholds (mph) of Wienhoff (2021) Table 4.2 for DOD
  ! 6, 7(-8), 9(+):  LB, EXP, UB
  real, parameter, dimension(3,3) :: thr_mph = reshape( (/ 104.0,113.0,142.0,   &
                                                          122.0,132.0,170.0,   &
                                                          142.0,153.0,198.0 /) , (/3,3/) )
  real, parameter :: mph2ms = 0.44704
  real    :: ib_frag_p10   = 0.04      ! P(DOD 10 | DOD 9)
  integer :: ib_dmg_seed   = 1         ! random seed
  integer :: ib_dod7_walls = 1         ! walls removed at DOD 7:  1 windward pair, 2 leeward, 3 random pair
  real    :: ib_wall_thick = 0.0       ! wall thickness (m);  0 = dx
  real    :: ib_dmg_z      = 0.0       ! wind height (m AGL);  0 = each building's roof height
  real    :: ib_dmg_tstart = 0.0       ! no damage before this model time (s)

  namelist /building_params/ ib_buildings_file,ib_smooth,ib_max_radius,ib_ramp_width, &
                             ib_damage,ib_dmg_wind,ib_dmg_tavg,ib_dmg_bound,ib_dmg_vthr, &
                             ib_frag_med,ib_frag_beta,ib_frag_p10,ib_dmg_seed,          &
                             ib_dod7_walls,ib_wall_thick,ib_dmg_z,ib_dmg_tstart

  integer :: nb = 0
  double precision, allocatable, dimension(:) :: bxg,byg    ! centre at domainloc = 0
  real, allocatable, dimension(:) :: bz1,bhx,bhy,bhz
  ! roof:  eave height above the base (0:  flat roof), ridge direction
  ! (1 x, 2 y), flat-roof thickness, number of gable steps
  real, allocatable, dimension(:) :: bhe,btr
  integer, allocatable, dimension(:) :: brdg,bns
  ! damage state:  degree of damage, removed walls (1 west, 2 east,
  ! 4 south, 8 north), DOD 10 drawn
  integer, allocatable, dimension(:) :: dod,wrm,d10
  ! parts (boxes):  owner, extent relative to the building's centre (x, y)
  ! and above ground (z)
  integer :: npart = 0 , npmax = 0
  integer, allocatable, dimension(:) :: pown
  real, allocatable, dimension(:) :: px1,px2,py1,py2,pz1,pz2
  real :: wthk = 0.0
  ! wind samples:  first-1 and count per building, offsets from the
  ! centre, height per building
  integer :: nsamp = 0
  integer, allocatable, dimension(:) :: soff,scnt
  real, allocatable, dimension(:) :: sxo,syo,szs
  real, allocatable, dimension(:,:) :: sbuf,rbuf
  ! processor 0:  speed history (time, sample), step lengths, pointer,
  ! time accumulated;  largest wind so far, random numbers
  integer :: nbuf = 1 , hptr = 0
  double precision :: htot = 0.0d0
  real, allocatable, dimension(:,:) :: hbuf
  real, allocatable, dimension(:) :: hdt,vpk,qrn
  integer(kind=8) :: rngs = 1
  real :: vthr(3) = 0.0

  integer :: kmx = 1                   ! levels touched (u,v:  1..kmx;  w:  1..kmx+1)
  real :: rgate = 0.0                  ! gate radius (0 = none)
  real :: ugr = 0.0 , vgr = 0.0        ! ground (= building) velocity
  real :: dtcur = 1.0                  ! large time step of the masks
  double precision :: dlx0 = 0.0d0 , dly0 = 0.0d0   ! domain location at the start of the step
  ! regions (i1,i2,j1,j2) where the masks were set last time (to clear them)
  integer :: nbox = -1
  integer, allocatable, dimension(:,:) :: boxes

  ! masks, and drag weights (1/m) for walls normal to x, y, z
  real, allocatable, dimension(:,:,:) :: au,av,aw
  ! points just outside a wall (in the direction of their component):
  ! side of the next point further out (-1, +1;  0 = none) and the
  ! interpolation weight d/(d+dn) (d:  distance to the wall)
  integer, allocatable, dimension(:,:,:) :: su,sv,sw
  real, allocatable, dimension(:,:,:) :: qu,qv,qw
  real, allocatable, dimension(:,:,:) :: duy,duz,dvx,dvz,dwx,dwy
  ! masks at the lowest level (for the TLM)
  real, allocatable, dimension(:,:) :: ib7_mu,ib7_mv
  ! solid fraction of scalar cells, and the neighbour-average pressure
  real, allocatable, dimension(:,:,:) :: as,ptar
  ! cut cells (ib_smooth = 2):  closed (covered) fraction of the u, v, w
  ! faces, and the fluid velocities saved while the mixture velocities
  ! are in place (ib7_mix, ib7_unmix)
  real, allocatable, dimension(:,:,:) :: cu,cv,cw,uo,vo,wo
  real, parameter :: cfull = 0.9999

  CONTAINS

!-----------------------------------------------------------------------

    subroutine ib7_params_read
    use input, only : myid,do_ib,ib_init,terrain_flag,axisymm,psolver
#ifdef MPI
    use mpi
#endif
    implicit none
    integer :: ios,ierr

    if( myid.eq.0 )then
      open(unit=20,file='namelist.input',form='formatted',status='old',     &
           access='sequential',err=8090)
      read(20,nml=building_params,iostat=ios)
      if( ios.gt.0 )then
        print *
        print *,'  8091: error reading building_params section of namelist.input '
        print *
        call stopcm1
      endif
      close(unit=20)
    endif

#ifdef MPI
    call MPI_BCAST(ib_buildings_file,256,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_smooth    ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_max_radius,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_ramp_width,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_damage    ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_dmg_wind  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_dmg_tavg  ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_dmg_bound ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_dmg_vthr  ,3,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_frag_med  ,9,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_frag_beta ,9,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_frag_p10  ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_dmg_seed  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_dod7_walls,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_wall_thick,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_dmg_z     ,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(ib_dmg_tstart,1,MPI_REAL   ,0,MPI_COMM_WORLD,ierr)
#endif

    IF( do_ib .and. ib_init.eq.7 )THEN
      if( terrain_flag .or. axisymm.ne.0 .or. ib_smooth.lt.0 .or. ib_smooth.gt.2 )then
        if( myid.eq.0 )then
          print *
          print *,'  8092: ib_init = 7 needs no terrain, axisymm = 0, ib_smooth = 0, 1 or 2 '
          print *
        endif
        call stopcm1
      endif
      if( ib_damage.lt.0 .or. ib_damage.gt.2 .or. ib_dmg_wind.lt.1 .or. ib_dmg_wind.gt.2 .or.  &
          ib_dmg_tavg.le.0.0 .or. ib_dmg_bound.lt.1 .or. ib_dmg_bound.gt.3 .or.               &
          ib_dod7_walls.lt.1 .or. ib_dod7_walls.gt.3 .or. ib_wall_thick.lt.0.0 .or.           &
          ib_frag_p10.lt.0.0 .or. ib_frag_p10.gt.1.0 .or. ib_dmg_z.lt.0.0 )then
        if( myid.eq.0 )then
          print *
          print *,'  8098: building_params:  ib_damage = 0..2, ib_dmg_wind = 1..2, ib_dmg_tavg > 0, '
          print *,'        ib_dmg_bound = 1..3, ib_dod7_walls = 1..3, ib_wall_thick >= 0, '
          print *,'        0 <= ib_frag_p10 <= 1, ib_dmg_z >= 0 '
          print *
        endif
        call stopcm1
      endif
      if( minval(ib_frag_med).lt.0.0 .or. minval(ib_frag_beta).lt.0.0 )then
        if( myid.eq.0 )then
          print *
          print *,'  8099: ib_frag_med and ib_frag_beta must be >= 0 (0:  default) '
          print *
        endif
        call stopcm1
      endif
      if( ib_smooth.eq.2 .and. psolver.ne.2 .and. psolver.ne.7 )then
        if( myid.eq.0 )then
          print *
          print *,'  8097: ib_smooth = 2 (cut cells) needs psolver = 2 or 7 '
          print *
        endif
        call stopcm1
      endif
    ENDIF

    return

8090 continue
    print *
    print *,'  8090: error opening namelist.input (building_params) '
    print *
    call stopcm1

    end subroutine ib7_params_read

!-----------------------------------------------------------------------

    subroutine ib7_params_print(dowr,outfile)
    use input, only : do_ib,ib_init
    implicit none
    logical, intent(in) :: dowr
    integer, intent(in) :: outfile

    if( .not. dowr ) return
    if( .not.( do_ib .and. ib_init.eq.7 ) ) return
    write(outfile,*)
    write(outfile,*) '  building_params (ib_init = 7):'
    write(outfile,*) 'ib_buildings_file = ',trim(ib_buildings_file)
    write(outfile,*) 'ib_smooth         = ',ib_smooth
    write(outfile,*) 'ib_max_radius     = ',ib_max_radius
    write(outfile,*) 'ib_ramp_width     = ',ib_ramp_width
    write(outfile,*) 'ib_damage         = ',ib_damage
    if( ib_damage.ge.1 )then
      write(outfile,*) 'ib_dmg_wind       = ',ib_dmg_wind
      write(outfile,*) 'ib_dmg_tavg       = ',ib_dmg_tavg
      write(outfile,*) 'ib_dmg_bound      = ',ib_dmg_bound
      write(outfile,*) 'ib_dmg_vthr       = ',ib_dmg_vthr
      write(outfile,*) 'ib_frag_med       = ',ib_frag_med
      write(outfile,*) 'ib_frag_beta      = ',ib_frag_beta
      write(outfile,*) 'ib_frag_p10       = ',ib_frag_p10
      write(outfile,*) 'ib_dmg_seed       = ',ib_dmg_seed
      write(outfile,*) 'ib_dod7_walls     = ',ib_dod7_walls
      write(outfile,*) 'ib_wall_thick     = ',ib_wall_thick
      write(outfile,*) 'ib_dmg_z          = ',ib_dmg_z
      write(outfile,*) 'ib_dmg_tstart     = ',ib_dmg_tstart
    endif
    write(outfile,*)

    end subroutine ib7_params_print

!-----------------------------------------------------------------------
!  read the buildings, allocate (before init3d);  ringon:  circular eddy
!  recycling is on (automatic gate)

    subroutine ib7_setup(sigmaf,ringon,dowr,outfile)
    use input, only : ib,ie,jb,je,kb,ke,nk,myid,recycle_cap_loc_m,recycle_inj_loc_m,dx
#ifdef MPI
    use mpi
#endif
    implicit none
    real, intent(in), dimension(kb:ke+1) :: sigmaf
    logical, intent(in) :: ringon,dowr
    integer, intent(in) :: outfile

    integer :: ios,n,nf,ierr,k
    character(len=512) :: line
    double precision :: v(9)
    real :: ztop

    if( myid.eq.0 )then
      open(unit=121,file=trim(ib_buildings_file),status='old',action='read',iostat=ios)
      if( ios.ne.0 )then
        print *
        print *,'  8093: cannot open the buildings file ',trim(ib_buildings_file)
        print *
        call stopcm1
      endif
      nb = 0
      do
        read(121,'(A)',iostat=ios) line
        if( ios.ne.0 ) exit
        line = adjustl(line)
        if( len_trim(line).eq.0 .or. line(1:1).eq.'#' ) cycle
        nb = nb + 1
      enddo
      rewind(121)
    endif
#ifdef MPI
    call MPI_BCAST(nb,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
#endif
    allocate( bxg(max(1,nb)) , byg(max(1,nb)) , bz1(max(1,nb)) , bhx(max(1,nb)) ,  &
              bhy(max(1,nb)) , bhz(max(1,nb)) )
    bxg = 0.0d0 ; byg = 0.0d0 ; bz1 = 0.0 ; bhx = 0.0 ; bhy = 0.0 ; bhz = 0.0
    allocate( bhe(max(1,nb)) , btr(max(1,nb)) , brdg(max(1,nb)) , bns(max(1,nb)) )
    bhe = 0.0 ; btr = 0.0 ; brdg = 0 ; bns = 0

    if( myid.eq.0 )then
      n = 0
      do
        read(121,'(A)',iostat=ios) line
        if( ios.ne.0 ) exit
        line = adjustl(line)
        if( len_trim(line).eq.0 .or. line(1:1).eq.'#' ) cycle
        n = n + 1
        ! id xc yc zbase hx hy hz [he [ridge]]
        v = 0.0d0
        read(line,*,iostat=ios) v(1:9)
        nf = 9
        if( ios.ne.0 )then
          v = 0.0d0
          read(line,*,iostat=ios) v(1:8)
          nf = 8
        endif
        if( ios.ne.0 )then
          v = 0.0d0
          read(line,*,iostat=ios) v(1:7)
          nf = 7
        endif
        if( ios.ne.0 )then
          print *,'  8094: cannot read building line ',n,':  ',trim(line)
          call stopcm1
        endif
        if( v(5).le.0.0d0 .or. v(6).le.0.0d0 .or. v(7).le.0.0d0 .or. v(4).lt.0.0d0 .or.  &
            v(8).lt.0.0d0 .or. nint(v(9)).lt.0 .or. nint(v(9)).gt.2 )then
          print *,'  8096: building sizes must be > 0, zbase >= 0, he >= 0, ridge = 0, 1 or 2:  ',trim(line)
          call stopcm1
        endif
        bxg(n) = v(2) ; byg(n) = v(3)
        bz1(n) = v(4) ; bhx(n) = v(5) ; bhy(n) = v(6) ; bhz(n) = v(7)
        ! eave height (a gable roof above it;  0 or >= hz:  flat roof), and
        ! the ridge direction (0:  along the longer side)
        bhe(n) = v(8)
        if( bhe(n).ge.bhz(n) ) bhe(n) = 0.0
        brdg(n) = nint(v(9))
        if( brdg(n).eq.0 )then
          brdg(n) = 1
          if( bhy(n).gt.bhx(n) ) brdg(n) = 2
        endif
      enddo
      close(unit=121)
    endif
#ifdef MPI
    if( nb.gt.0 )then
      call MPI_BCAST(bxg,nb,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(byg,nb,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(bz1,nb,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(bhx,nb,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(bhy,nb,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(bhz,nb,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(bhe,nb,MPI_REAL,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(brdg,nb,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    endif
#endif

    ! levels:  up to one level above the highest roof
    ztop = 0.0
    do n=1,nb
      ztop = max( ztop , bz1(n)+bhz(n) )
    enddo
    kmx = 1
    do k=1,nk
      if( sigmaf(k).le.ztop ) kmx = k
    enddo
    kmx = min( nk-1 , kmx+2 )

    rgate = 0.0
    if( ib_max_radius.gt.0.0 )then
      rgate = ib_max_radius
    elseif( ringon )then
      rgate = min( recycle_cap_loc_m , recycle_inj_loc_m ) - 10.0
    endif

    allocate( au(ib:ie+1,jb:je,kmx) , av(ib:ie,jb:je+1,kmx) , aw(ib:ie,jb:je,kmx+1) )
    allocate( su(ib:ie+1,jb:je,kmx) , sv(ib:ie,jb:je+1,kmx) , sw(ib:ie,jb:je,kmx+1) )
    allocate( qu(ib:ie+1,jb:je,kmx) , qv(ib:ie,jb:je+1,kmx) , qw(ib:ie,jb:je,kmx+1) )
    su = 0 ; sv = 0 ; sw = 0 ; qu = 0.0 ; qv = 0.0 ; qw = 0.0
    allocate( duy(ib:ie+1,jb:je,kmx) , duz(ib:ie+1,jb:je,kmx) )
    allocate( dvx(ib:ie,jb:je+1,kmx) , dvz(ib:ie,jb:je+1,kmx) )
    allocate( dwx(ib:ie,jb:je,kmx+1) , dwy(ib:ie,jb:je,kmx+1) )
    au = 0.0 ; av = 0.0 ; aw = 0.0
    duy = 0.0 ; duz = 0.0 ; dvx = 0.0 ; dvz = 0.0 ; dwx = 0.0 ; dwy = 0.0
    allocate( ib7_mu(ib:ie+1,jb:je) , ib7_mv(ib:ie,jb:je+1) )
    ib7_mu = 0.0 ; ib7_mv = 0.0
    allocate( as(ib:ie,jb:je,kmx) , ptar(ib:ie,jb:je,kmx) )
    as = 0.0 ; ptar = 0.0
    allocate( cu(ib:ie+1,jb:je,kmx) , cv(ib:ie,jb:je+1,kmx) , cw(ib:ie,jb:je,kmx+1) )
    allocate( uo(ib:ie+1,jb:je,kmx) , vo(ib:ie,jb:je+1,kmx) , wo(ib:ie,jb:je,kmx+1) )
    cu = 0.0 ; cv = 0.0 ; cw = 0.0 ; uo = 0.0 ; vo = 0.0 ; wo = 0.0

    ! roofs:  flat-roof thickness (one grid level at the top), gable steps
    ! (one per grid level between the eave and the ridge)
    do n=1,nb
      ztop = bz1(n)+bhz(n)
      k = 1
      do while( k.lt.nk .and. sigmaf(k+1).lt.ztop )
        k = k+1
      enddo
      btr(n) = min( 0.5*bhz(n) , sigmaf(k+1)-sigmaf(k) )
      if( bhe(n).gt.0.0 )then
        k = 1
        do while( k.lt.nk .and. sigmaf(k+1).le.bz1(n)+bhe(n) )
          k = k+1
        enddo
        bns(n) = max( 1 , min( 50 , nint( (bhz(n)-bhe(n))/(sigmaf(k+1)-sigmaf(k)) ) ) )
      endif
    enddo
    wthk = ib_wall_thick
    if( wthk.le.0.0 ) wthk = dx

    ! parts:  at most the intact parts, or four walls
    allocate( dod(max(1,nb)) , wrm(max(1,nb)) , d10(max(1,nb)) )
    dod = 0 ; wrm = 0 ; d10 = 0
    npmax = 0
    do n=1,nb
      npmax = npmax + max( 4 , 1+bns(n) )
    enddo
    allocate( pown(max(1,npmax)) , px1(max(1,npmax)) , px2(max(1,npmax)) , py1(max(1,npmax)) ,  &
              py2(max(1,npmax)) , pz1(max(1,npmax)) , pz2(max(1,npmax)) )

    if( ib_damage.ge.1 ) call ib7_dmg_setup(sigmaf,dowr,outfile)
    call ib7_parts

    if( dowr )then
      write(outfile,*)
      write(outfile,*) '  ib_init = 7:  ',nb,' buildings from ',trim(ib_buildings_file)
      do n=1,nb
        write(outfile,'(4x,i5,7f12.2,i3,i4)') n,bxg(n),byg(n),bz1(n),bhx(n),bhy(n),bhz(n),bhe(n),brdg(n),bns(n)
      enddo
      write(outfile,*) '    levels used (kmx) = ',kmx
      write(outfile,*) '    gate radius (0 = none) = ',rgate
      write(outfile,*) '    ib_smooth = ',ib_smooth
      write(outfile,*)
    endif

    end subroutine ib7_setup

!-----------------------------------------------------------------------
!  1-D helpers

    real function ovl(a1,a2,b1,b2)
    ! fraction of [a1,a2] covered by [b1,b2]
    implicit none
    real, intent(in) :: a1,a2,b1,b2
    ovl = max( 0.0 , min(a2,b2)-max(a1,b1) )/max( 1.0e-10 , a2-a1 )
    end function ovl

    real function cov(a1,a2,am,b1,b2)
    ! tangential coverage of the control volume [a1,a2] (centre am)
    implicit none
    real, intent(in) :: a1,a2,am,b1,b2
    if( ib_smooth.ge.1 )then
      cov = ovl(a1,a2,b1,b2)
    else
      cov = 0.0
      if( am.ge.b1 .and. am.le.b2 ) cov = 1.0
    endif
    end function cov

    real function nrm(x,wlo,whi,b1,b2)
    ! normal factor of a point at x:  1 inside [b1,b2] (closed), linear
    ! to 0 at one grid spacing outside (wlo below b1, whi above b2)
    implicit none
    real, intent(in) :: x,wlo,whi,b1,b2
    if( x.ge.b1 .and. x.le.b2 )then
      nrm = 1.0
    elseif( ib_smooth.eq.0 )then
      nrm = 0.0
    elseif( x.lt.b1 )then
      nrm = max( 0.0 , 1.0-(b1-x)/max(1.0e-6,wlo) )
    else
      nrm = max( 0.0 , 1.0-(x-b2)/max(1.0e-6,whi) )
    endif
    end function nrm

    subroutine side(x,xlo,xhi,b1,b2,s,q)
    ! a point at x outside [b1,b2] (in the smooth mask's ramp):  side of
    ! the next grid point further out (xlo below, xhi above), and the
    ! linear-interpolation weight d/(d+dn) between the wall and that point
    implicit none
    real, intent(in) :: x,xlo,xhi,b1,b2
    integer, intent(out) :: s
    real, intent(out) :: q
    real :: d
    s = 0
    q = 0.0
    if( ib_smooth.lt.1 ) return
    if( x.lt.b1 )then
      d = b1-x
      if( x-xlo.gt.0.0 )then
        s = -1 ; q = d/(d+(x-xlo))
      endif
    elseif( x.gt.b2 )then
      d = x-b2
      if( xhi-x.gt.0.0 )then
        s = +1 ; q = d/(d+(xhi-x))
      endif
    endif
    end subroutine side

    real function inn(x,b1,b2,w)
    ! 1 if x is in [b1,b2] (closed;  tolerance 1e-4 of the spacing w)
    implicit none
    real, intent(in) :: x,b1,b2,w
    real :: t
    t = 1.0e-4*abs(w)
    inn = 0.0
    if( x.ge.b1-t .and. x.le.b2+t ) inn = 1.0
    end function inn

    real function hat(d,w)
    ! drag weight at distance d outside a wall (cell size w):  1 at d=w/2
    implicit none
    real, intent(in) :: d,w
    if( ib_smooth.ge.1 )then
      hat = max( 0.0 , 1.0-abs(d-0.5*w)/w )
    else
      hat = 0.0
      if( d.gt.0.0 .and. d.lt.w ) hat = 1.0
    endif
    end function hat

    real function gate(x,y)
    use input, only : centerx,centery
    implicit none
    real, intent(in) :: x,y
    real :: r
    if( rgate.le.0.0 )then
      gate = 1.0
    else
      r = sqrt( (x-centerx)**2 + (y-centery)**2 )
      if( ib_ramp_width.gt.0.0 )then
        gate = max( 0.0 , min( 1.0 , (rgate-r)/ib_ramp_width ) )
      else
        gate = 0.0
        if( r.lt.rgate ) gate = 1.0
      endif
    endif
    end function gate

!-----------------------------------------------------------------------
!  masks and drag weights for this time step (before solve1):  building
!  positions at the middle of the step (dlx,dly:  domain location at the
!  start of the step)

    subroutine ib7_update(xh,yh,xf,yf,sigma,sigmaf,dlx,dly,dt)
    use input, only : ib,ie,jb,je,kb,ke
    implicit none
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(jb:je) :: yh
    real, intent(in), dimension(ib:ie+1) :: xf
    real, intent(in), dimension(jb:je+1) :: yf
    real, intent(in), dimension(kb:ke) :: sigma
    real, intent(in), dimension(kb:ke+1) :: sigmaf
    double precision, intent(in) :: dlx,dly
    real, intent(in) :: dt

    dlx0 = dlx
    dly0 = dly
    dtcur = dt
    call ib7_masks(xh,yh,xf,yf,sigma,sigmaf,0.5*dt)

    end subroutine ib7_update

!-----------------------------------------------------------------------
!  cut cells (ib_smooth = 2):  masks at a time tofs after the start of
!  the step, for each acoustic step (the closed fractions then follow a
!  moving wall during the step;  with masks fixed for a whole step the
!  fluid volume of a cut cell would change in jumps, which drives
!  pressure pulses);  tofs < 0:  back to the middle of the step

    subroutine ib7_substep(xh,yh,xf,yf,sigma,sigmaf,tofs)
    use input, only : ib,ie,jb,je,kb,ke,imove
    implicit none
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(jb:je) :: yh
    real, intent(in), dimension(ib:ie+1) :: xf
    real, intent(in), dimension(jb:je+1) :: yf
    real, intent(in), dimension(kb:ke) :: sigma
    real, intent(in), dimension(kb:ke+1) :: sigmaf
    real, intent(in) :: tofs

    if( nb.le.0 .or. ib_smooth.ne.2 .or. imove.ne.1 ) return
    if( tofs.ge.0.0 )then
      call ib7_masks(xh,yh,xf,yf,sigma,sigmaf,tofs)
    else
      call ib7_masks(xh,yh,xf,yf,sigma,sigmaf,0.5*dtcur)
    endif

    end subroutine ib7_substep

!-----------------------------------------------------------------------

    subroutine ib7_masks(xh,yh,xf,yf,sigma,sigmaf,tofs)
    use input, only : ib,ie,jb,je,kb,ke,umove,vmove,wbc,sbc,minx,maxx,miny,maxy
    implicit none
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(jb:je) :: yh
    real, intent(in), dimension(ib:ie+1) :: xf
    real, intent(in), dimension(jb:je+1) :: yf
    real, intent(in), dimension(kb:ke) :: sigma
    real, intent(in), dimension(kb:ke+1) :: sigmaf
    real, intent(in) :: tofs

    integer :: n,i,j,k,ix,iy,nix,niy,i1,i2,j1,j2,m,mp
    double precision :: xs,ys,xlen,ylen,xc,yc
    real :: x1,x2,y1,y2,z1,z2,g,a,d
    real, dimension(ib:ie+1) :: fxu,fxv,cxu,cxv
    real, dimension(jb:je+1) :: fyv,fyu,cyu,cyv
    real, dimension(kb:ke+1) :: fzw,czu,czw
    integer, dimension(ib:ie+1) :: sxu
    integer, dimension(jb:je+1) :: syv
    integer, dimension(kb:ke+1) :: szw
    real, dimension(ib:ie+1) :: qxu
    real, dimension(jb:je+1) :: qyv
    real, dimension(kb:ke+1) :: qzw
    ! cut cells:  face inside the box (closed interval) in its normal direction
    real, dimension(ib:ie+1) :: ixu
    real, dimension(jb:je+1) :: iyv
    real, dimension(kb:ke+1) :: izw

    ugr = -umove
    vgr = -vmove

    ! clear the masks (only where they were set last time)
    if( nbox.lt.0 )then
      au = 0.0 ; av = 0.0 ; aw = 0.0
      duy = 0.0 ; duz = 0.0 ; dvx = 0.0 ; dvz = 0.0 ; dwx = 0.0 ; dwy = 0.0
      as = 0.0
      cu = 0.0 ; cv = 0.0 ; cw = 0.0
      su = 0 ; sv = 0 ; sw = 0 ; qu = 0.0 ; qv = 0.0 ; qw = 0.0
      allocate( boxes(4,max(1,9*npmax)) )
    else
      do m=1,nbox
        i1 = boxes(1,m) ; i2 = boxes(2,m) ; j1 = boxes(3,m) ; j2 = boxes(4,m)
        au(i1:i2+1,j1:j2,:) = 0.0 ; av(i1:i2,j1:j2+1,:) = 0.0 ; aw(i1:i2,j1:j2,:) = 0.0
        duy(i1:i2+1,j1:j2,:) = 0.0 ; duz(i1:i2+1,j1:j2,:) = 0.0
        dvx(i1:i2,j1:j2+1,:) = 0.0 ; dvz(i1:i2,j1:j2+1,:) = 0.0
        dwx(i1:i2,j1:j2,:) = 0.0 ; dwy(i1:i2,j1:j2,:) = 0.0
        as(i1:i2,j1:j2,:) = 0.0
        cu(i1:i2+1,j1:j2,:) = 0.0 ; cv(i1:i2,j1:j2+1,:) = 0.0 ; cw(i1:i2,j1:j2,:) = 0.0
        su(i1:i2+1,j1:j2,:) = 0 ; sv(i1:i2,j1:j2+1,:) = 0 ; sw(i1:i2,j1:j2,:) = 0
        qu(i1:i2+1,j1:j2,:) = 0.0 ; qv(i1:i2,j1:j2+1,:) = 0.0 ; qw(i1:i2,j1:j2,:) = 0.0
      enddo
    endif
    nbox = 0
    ib7_mu = 0.0 ; ib7_mv = 0.0
    if( nb.le.0 ) return

    xs = dlx0 + dble(tofs)*dble(umove)
    ys = dly0 + dble(tofs)*dble(vmove)
    xlen = dble(maxx-minx)
    ylen = dble(maxy-miny)
    nix = 0
    niy = 0
    if( wbc.eq.1 ) nix = 1
    if( sbc.eq.1 ) niy = 1

    bldg:  DO mp=1,npart
      n = pown(mp)
      xc = bxg(n) - xs
      yc = byg(n) - ys
      ! periodic:  wrap into the domain, and use the images on each side
      if( nix.eq.1 ) xc = dble(minx) + modulo( xc-dble(minx) , xlen )
      if( niy.eq.1 ) yc = dble(miny) + modulo( yc-dble(miny) , ylen )
      z1 = pz1(mp)
      z2 = pz2(mp)

      ! vertical factors (independent of the image)
      do k=1,kmx
        czu(k) = cov(sigmaf(k),sigmaf(k+1),sigma(k),z1,z2)
      enddo
      do k=1,kmx+1
        fzw(k) = nrm(sigmaf(k),sigmaf(min(k+1,ke+1))-sigmaf(k),sigmaf(k)-sigmaf(max(k-1,kb)),z1,z2)
        call side(sigmaf(k),sigmaf(max(k-1,kb)),sigmaf(min(k+1,ke+1)),z1,z2,szw(k),qzw(k))
        if( k.ge.2 )then
          czw(k) = cov(sigma(k-1),sigma(k),sigmaf(k),z1,z2)
        else
          czw(k) = 0.0
        endif
        izw(k) = inn(sigmaf(k),z1,z2,sigmaf(min(k+1,ke+1))-sigmaf(max(k-1,kb)))
      enddo

      do iy=-niy,niy
      do ix=-nix,nix
        x1 = sngl( xc + dble(ix)*xlen + dble(px1(mp)) )
        x2 = sngl( xc + dble(ix)*xlen + dble(px2(mp)) )
        y1 = sngl( yc + dble(iy)*ylen + dble(py1(mp)) )
        y2 = sngl( yc + dble(iy)*ylen + dble(py2(mp)) )
        if( x2.lt.xf(ib)-100.0*(xf(ib+1)-xf(ib)) .or. x1.gt.xf(ie+1)+100.0*(xf(ie+1)-xf(ie)) ) cycle
        if( y2.lt.yf(jb)-100.0*(yf(jb+1)-yf(jb)) .or. y1.gt.yf(je+1)+100.0*(yf(je+1)-yf(je)) ) cycle

        ! index box of this image (3 cells around it;  the masks are 0 outside)
        i1 = ib
        do while( i1.lt.ie .and. xf(min(i1+4,ie+1)).lt.x1 )
          i1 = i1+1
        enddo
        i2 = ie
        do while( i2.gt.i1 .and. xf(max(i2-3,ib)).gt.x2 )
          i2 = i2-1
        enddo
        j1 = jb
        do while( j1.lt.je .and. yf(min(j1+4,je+1)).lt.y1 )
          j1 = j1+1
        enddo
        j2 = je
        do while( j2.gt.j1 .and. yf(max(j2-3,jb)).gt.y2 )
          j2 = j2-1
        enddo
        if( xf(i1).gt.x2 .or. xf(i2+1).lt.x1 .or. yf(j1).gt.y2 .or. yf(j2+1).lt.y1 ) cycle
        nbox = nbox+1
        boxes(1,nbox) = i1 ; boxes(2,nbox) = i2 ; boxes(3,nbox) = j1 ; boxes(4,nbox) = j2

        ! horizontal factors:  normal (fx*, fy*) and coverage (cx*, cy*)
        do i=ib,ie+1
          fxu(i) = nrm(xf(i),xf(min(i+1,ie+1))-xf(i),xf(i)-xf(max(i-1,ib)),x1,x2)
          call side(xf(i),xf(max(i-1,ib)),xf(min(i+1,ie+1)),x1,x2,sxu(i),qxu(i))
          if( i.ge.ib+1 )then
            cxu(i) = cov(xh(i-1),xh(i),xf(i),x1,x2)
          else
            cxu(i) = 0.0
          endif
          ixu(i) = inn(xf(i),x1,x2,xf(min(i+1,ie+1))-xf(max(i-1,ib)))
        enddo
        do i=ib,ie
          cxv(i) = cov(xf(i),xf(i+1),xh(i),x1,x2)
        enddo
        do j=jb,je+1
          fyv(j) = nrm(yf(j),yf(min(j+1,je+1))-yf(j),yf(j)-yf(max(j-1,jb)),y1,y2)
          call side(yf(j),yf(max(j-1,jb)),yf(min(j+1,je+1)),y1,y2,syv(j),qyv(j))
          if( j.ge.jb+1 )then
            cyv(j) = cov(yh(j-1),yh(j),yf(j),y1,y2)
          else
            cyv(j) = 0.0
          endif
          iyv(j) = inn(yf(j),y1,y2,yf(min(j+1,je+1))-yf(max(j-1,jb)))
        enddo
        do j=jb,je
          cyu(j) = cov(yf(j),yf(j+1),yh(j),y1,y2)
        enddo

        !-----  u points  -----
        do k=1,kmx
        do j=j1,j2
        do i=max(ib+1,i1),i2+1
          ! closed fraction (cut cells)
          a = ixu(i)*cyu(j)*czu(k)
          if( a.gt.0.0 ) cu(i,j,k) = min( 1.0 , cu(i,j,k)+a*gate(xf(i),yh(j)) )
          ! mask
          a = fxu(i)*cyu(j)*czu(k)
          if( a.gt.0.0 )then
            g = gate(xf(i),yh(j))
            au(i,j,k) = min( 1.0 , au(i,j,k)+a*g )
            if( sxu(i).ne.0 )then
              su(i,j,k) = sxu(i) ; qu(i,j,k) = qxu(i)
            endif
          endif
          ! drag from the walls normal to y (south, north) and z (roof, floor)
          if( cxu(i).gt.0.0 )then
            g = -1.0
            if( czu(k).gt.0.0 )then
              d = max( y1-yh(j) , yh(j)-y2 )
              a = cxu(i)*czu(k)*hat(d,yf(j+1)-yf(j))/(yf(j+1)-yf(j))
              if( a.gt.0.0 )then
                g = gate(xf(i),yh(j))
                duy(i,j,k) = duy(i,j,k) + a*g
              endif
            endif
            if( cyu(j).gt.0.0 )then
              d = max( z1-sigma(k) , sigma(k)-z2 )
              a = cxu(i)*cyu(j)*hat(d,sigmaf(k+1)-sigmaf(k))/(sigmaf(k+1)-sigmaf(k))
              if( a.gt.0.0 )then
                if( g.lt.0.0 ) g = gate(xf(i),yh(j))
                duz(i,j,k) = duz(i,j,k) + a*g
              endif
            endif
          endif
        enddo
        enddo
        enddo

        !-----  v points  -----
        do k=1,kmx
        do j=max(jb+1,j1),j2+1
        do i=i1,i2
          a = cxv(i)*iyv(j)*czu(k)
          if( a.gt.0.0 ) cv(i,j,k) = min( 1.0 , cv(i,j,k)+a*gate(xh(i),yf(j)) )
          a = cxv(i)*fyv(j)*czu(k)
          if( a.gt.0.0 )then
            g = gate(xh(i),yf(j))
            av(i,j,k) = min( 1.0 , av(i,j,k)+a*g )
            if( syv(j).ne.0 )then
              sv(i,j,k) = syv(j) ; qv(i,j,k) = qyv(j)
            endif
          endif
          if( cyv(j).gt.0.0 )then
            g = -1.0
            if( czu(k).gt.0.0 )then
              d = max( x1-xh(i) , xh(i)-x2 )
              a = cyv(j)*czu(k)*hat(d,xf(i+1)-xf(i))/(xf(i+1)-xf(i))
              if( a.gt.0.0 )then
                g = gate(xh(i),yf(j))
                dvx(i,j,k) = dvx(i,j,k) + a*g
              endif
            endif
            if( cxv(i).gt.0.0 )then
              d = max( z1-sigma(k) , sigma(k)-z2 )
              a = cxv(i)*cyv(j)*hat(d,sigmaf(k+1)-sigmaf(k))/(sigmaf(k+1)-sigmaf(k))
              if( a.gt.0.0 )then
                if( g.lt.0.0 ) g = gate(xh(i),yf(j))
                dvz(i,j,k) = dvz(i,j,k) + a*g
              endif
            endif
          endif
        enddo
        enddo
        enddo

        !-----  scalar cells:  solid fraction  -----
        do k=1,kmx
        do j=j1,j2
        do i=i1,i2
          a = cxv(i)*cyu(j)*czu(k)
          if( a.gt.0.0 )then
            g = gate(xh(i),yh(j))
            as(i,j,k) = min( 1.0 , as(i,j,k)+a*g )
          endif
        enddo
        enddo
        enddo

        !-----  w points  -----
        do k=1,kmx+1
        do j=j1,j2
        do i=i1,i2
          a = cxv(i)*cyu(j)*izw(k)
          if( a.gt.0.0 ) cw(i,j,k) = min( 1.0 , cw(i,j,k)+a*gate(xh(i),yh(j)) )
          a = cxv(i)*cyu(j)*fzw(k)
          if( a.gt.0.0 )then
            g = gate(xh(i),yh(j))
            aw(i,j,k) = min( 1.0 , aw(i,j,k)+a*g )
            if( szw(k).ne.0 )then
              sw(i,j,k) = szw(k) ; qw(i,j,k) = qzw(k)
            endif
          endif
          if( czw(k).gt.0.0 )then
            g = -1.0
            if( cyu(j).gt.0.0 )then
              d = max( x1-xh(i) , xh(i)-x2 )
              a = cyu(j)*czw(k)*hat(d,xf(i+1)-xf(i))/(xf(i+1)-xf(i))
              if( a.gt.0.0 )then
                g = gate(xh(i),yh(j))
                dwx(i,j,k) = dwx(i,j,k) + a*g
              endif
            endif
            if( cxv(i).gt.0.0 )then
              d = max( y1-yh(j) , yh(j)-y2 )
              a = cxv(i)*czw(k)*hat(d,yf(j+1)-yf(j))/(yf(j+1)-yf(j))
              if( a.gt.0.0 )then
                if( g.lt.0.0 ) g = gate(xh(i),yh(j))
                dwy(i,j,k) = dwy(i,j,k) + a*g
              endif
            endif
          endif
        enddo
        enddo
        enddo

      enddo
      enddo
    ENDDO  bldg

    ib7_mu(:,:) = au(:,:,1)
    ib7_mv(:,:) = av(:,:,1)

    end subroutine ib7_masks

!-----------------------------------------------------------------------
!  relax u,v toward the ground velocity:  frac = (time step)/dt
!  (dts/dt in the acoustic steps;  1 for a whole large step)

    subroutine ib7_force_uv(u3d,v3d,frac,ua,va)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj
    implicit none
    real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
    real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: v3d
    real, intent(in) :: frac
    ! velocity at the start of the step (halos valid):  the next point
    ! further out from a wall, for the interpolated target
    real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua
    real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va
    integer :: i,j,k
    real :: a,r,f

    if( nb.le.0 ) return
    IF( ib_smooth.eq.2 )THEN
      ! cut cells:  faces covered completely are set;  faces just outside
      ! a wall (in their direction) are relaxed toward the interpolated
      ! target;  partly covered faces are free
      !$omp parallel do default(shared) private(i,j,k,a,f)
      do k=1,kmx
        do j=1,nj
        do i=1,ni+1
          if( cu(i,j,k).ge.cfull )then
            u3d(i,j,k) = ugr
          elseif( su(i,j,k).ne.0 .and. au(i,j,k).gt.0.0 )then
            a = au(i,j,k)
            f = ugr + (ua(i+su(i,j,k),j,k)-ugr)*qu(i,j,k)
            u3d(i,j,k) = f + (u3d(i,j,k)-f)*(1.0-a)**frac
          endif
        enddo
        enddo
        do j=1,nj+1
        do i=1,ni
          if( cv(i,j,k).ge.cfull )then
            v3d(i,j,k) = vgr
          elseif( sv(i,j,k).ne.0 .and. av(i,j,k).gt.0.0 )then
            a = av(i,j,k)
            f = vgr + (va(i,j+sv(i,j,k),k)-vgr)*qv(i,j,k)
            v3d(i,j,k) = f + (v3d(i,j,k)-f)*(1.0-a)**frac
          endif
        enddo
        enddo
      enddo
      return
    ENDIF
    !$omp parallel do default(shared) private(i,j,k,a,r,f)
    do k=1,kmx
      do j=1,nj
      do i=1,ni+1
        a = au(i,j,k)
        if( a.ge.1.0 )then
          u3d(i,j,k) = ugr
        elseif( a.gt.0.0 )then
          f = ugr
          if( su(i,j,k).ne.0 ) f = ugr + (ua(i+su(i,j,k),j,k)-ugr)*qu(i,j,k)
          r = u3d(i,j,k)-f
          u3d(i,j,k) = f + r*(1.0-a)**frac
        endif
      enddo
      enddo
      do j=1,nj+1
      do i=1,ni
        a = av(i,j,k)
        if( a.ge.1.0 )then
          v3d(i,j,k) = vgr
        elseif( a.gt.0.0 )then
          f = vgr
          if( sv(i,j,k).ne.0 ) f = vgr + (va(i,j+sv(i,j,k),k)-vgr)*qv(i,j,k)
          r = v3d(i,j,k)-f
          v3d(i,j,k) = f + r*(1.0-a)**frac
        endif
      enddo
      enddo
    enddo

    end subroutine ib7_force_uv

!-----------------------------------------------------------------------

    subroutine ib7_force_w(w3d,frac,wa)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj
    implicit none
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: w3d
    real, intent(in) :: frac
    real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: wa
    integer :: i,j,k
    real :: a,r,f

    if( nb.le.0 ) return
    IF( ib_smooth.eq.2 )THEN
      !$omp parallel do default(shared) private(i,j,k,a,f)
      do k=1,kmx+1
      do j=1,nj
      do i=1,ni
        if( cw(i,j,k).ge.cfull )then
          w3d(i,j,k) = 0.0
        elseif( sw(i,j,k).ne.0 .and. aw(i,j,k).gt.0.0 )then
          a = aw(i,j,k)
          f = wa(i,j,k+sw(i,j,k))*qw(i,j,k)
          w3d(i,j,k) = f + (w3d(i,j,k)-f)*(1.0-a)**frac
        endif
      enddo
      enddo
      enddo
      return
    ENDIF
    !$omp parallel do default(shared) private(i,j,k,a,r,f)
    do k=1,kmx+1
      do j=1,nj
      do i=1,ni
        a = aw(i,j,k)
        if( a.ge.1.0 )then
          w3d(i,j,k) = 0.0
        elseif( a.gt.0.0 )then
          f = 0.0
          if( sw(i,j,k).ne.0 ) f = wa(i,j,k+sw(i,j,k))*qw(i,j,k)
          w3d(i,j,k) = f + (w3d(i,j,k)-f)*(1.0-a)**frac
        endif
      enddo
      enddo
    enddo

    end subroutine ib7_force_w

!-----------------------------------------------------------------------
!  Pressure inside buildings.  The velocity there is fixed, so nothing
!  would change the pressure:  a cell covered by a moving building keeps
!  the pressure it had in front of it and releases it into the wake when
!  it is uncovered (a pressure pulse at every grid crossing).  Instead
!  the pressure of covered cells relaxes (by their solid fraction) toward
!  the average of their neighbours every acoustic step (a Jacobi sweep),
!  which gives a smooth interior field between the front and the back.
!  ib7_ptarget:  neighbour averages from the pressure at the start of the
!  step (halos valid);  ib7_press:  after the pressure update.

    subroutine ib7_ptarget(pp)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj
    implicit none
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: pp
    integer :: i,j,k

    if( nb.le.0 ) return
    !$omp parallel do default(shared) private(i,j,k)
    do k=1,kmx
      do j=1,nj
      do i=1,ni
        if( as(i,j,k).gt.0.0 )then
          if( k.eq.1 )then
            ptar(i,j,k) = ( pp(i-1,j,k)+pp(i+1,j,k)+pp(i,j-1,k)+pp(i,j+1,k)      &
                           +pp(i,j,k+1) )*0.2
          else
            ptar(i,j,k) = ( pp(i-1,j,k)+pp(i+1,j,k)+pp(i,j-1,k)+pp(i,j+1,k)      &
                           +pp(i,j,k-1)+pp(i,j,k+1) )/6.0
          endif
        endif
      enddo
      enddo
    enddo

    end subroutine ib7_ptarget

    subroutine ib7_press(pp,ppd)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj
    implicit none
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: pp
    real, intent(inout), optional, dimension(ib:ie,jb:je,kb:ke) :: ppd
    integer :: i,j,k
    real :: d

    if( nb.le.0 ) return
    !$omp parallel do default(shared) private(i,j,k,d)
    do k=1,kmx
      do j=1,nj
      do i=1,ni
        if( as(i,j,k).gt.0.0 )then
          if( ib_smooth.eq.2 )then
            d = 0.0
            if( as(i,j,k).ge.cfull ) d = ptar(i,j,k)-pp(i,j,k)
          else
            d = as(i,j,k)*( ptar(i,j,k)-pp(i,j,k) )
          endif
          pp(i,j,k) = pp(i,j,k) + d
          if( present(ppd) ) ppd(i,j,k) = ppd(i,j,k) + d
        endif
      enddo
      enddo
    enddo

    end subroutine ib7_press

!-----------------------------------------------------------------------
!  Cut cells (ib_smooth = 2):  the u, v, w carried by the model are the
!  velocities of the fluid on the open part of each face.  The flux
!  through a face is the open part at the fluid velocity plus the closed
!  part at the building velocity,
!        U = (1-c)*u + c*ub        (c:  closed fraction of the face),
!  and this mixture flux is what enters continuity (the pressure
!  equation), the advection of scalars (small-step averages) and of
!  momentum.  For a cell cut by a moving wall the closed parts of its
!  faces carry exactly the volume swept by the wall, so the fluid
!  volume of the cell changes as it should (no mass source or sink
!  when a wall moves inside a cell;  cf. Seo and Mittal 2011, JCP).
!  ib7_mix:  replace u,v,w by the mixture velocities (saving them);
!  ib7_unmix:  restore them.

    subroutine ib7_mix(u3d,v3d,w3d)
    use input, only : ib,ie,jb,je,kb,ke
    implicit none
    real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
    real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: v3d
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: w3d
    integer :: i,j,k

    if( nb.le.0 .or. ib_smooth.ne.2 ) return
    !$omp parallel do default(shared) private(i,j,k)
    do k=1,kmx
      do j=jb,je
      do i=ib,ie+1
        uo(i,j,k) = u3d(i,j,k)
        if( cu(i,j,k).gt.0.0 ) u3d(i,j,k) = u3d(i,j,k)+cu(i,j,k)*(ugr-u3d(i,j,k))
      enddo
      enddo
      do j=jb,je+1
      do i=ib,ie
        vo(i,j,k) = v3d(i,j,k)
        if( cv(i,j,k).gt.0.0 ) v3d(i,j,k) = v3d(i,j,k)+cv(i,j,k)*(vgr-v3d(i,j,k))
      enddo
      enddo
    enddo
    !$omp parallel do default(shared) private(i,j,k)
    do k=1,kmx+1
      do j=jb,je
      do i=ib,ie
        wo(i,j,k) = w3d(i,j,k)
        if( cw(i,j,k).gt.0.0 ) w3d(i,j,k) = w3d(i,j,k)*(1.0-cw(i,j,k))
      enddo
      enddo
    enddo

    end subroutine ib7_mix

    subroutine ib7_unmix(u3d,v3d,w3d)
    use input, only : ib,ie,jb,je,kb,ke
    implicit none
    real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: u3d
    real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: v3d
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: w3d
    integer :: i,j,k

    if( nb.le.0 .or. ib_smooth.ne.2 ) return
    !$omp parallel do default(shared) private(i,j,k)
    do k=1,kmx
      do j=jb,je
      do i=ib,ie+1
        u3d(i,j,k) = uo(i,j,k)
      enddo
      enddo
      do j=jb,je+1
      do i=ib,ie
        v3d(i,j,k) = vo(i,j,k)
      enddo
      enddo
    enddo
    !$omp parallel do default(shared) private(i,j,k)
    do k=1,kmx+1
      do j=jb,je
      do i=ib,ie
        w3d(i,j,k) = wo(i,j,k)
      enddo
      enddo
    enddo

    end subroutine ib7_unmix

!  mass fluxes for momentum advection (rho0*u etc., no terrain)

    subroutine ib7_mixflux(rru,rrv,rrw,rho0)
    use input, only : ib,ie,jb,je,kb,ke
    implicit none
    real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: rru
    real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: rrv
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: rrw
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: rho0
    integer :: i,j,k

    if( nb.le.0 .or. ib_smooth.ne.2 ) return
    !$omp parallel do default(shared) private(i,j,k)
    do k=1,kmx
      do j=jb,je
      do i=ib,ie+1
        if( cu(i,j,k).gt.0.0 ) rru(i,j,k) = rru(i,j,k)+cu(i,j,k)*(rho0(1,1,k)*ugr-rru(i,j,k))
      enddo
      enddo
      do j=jb,je+1
      do i=ib,ie
        if( cv(i,j,k).gt.0.0 ) rrv(i,j,k) = rrv(i,j,k)+cv(i,j,k)*(rho0(1,1,k)*vgr-rrv(i,j,k))
      enddo
      enddo
    enddo
    !$omp parallel do default(shared) private(i,j,k)
    do k=2,kmx+1
      do j=jb,je
      do i=ib,ie
        if( cw(i,j,k).gt.0.0 ) rrw(i,j,k) = rrw(i,j,k)*(1.0-cw(i,j,k))
      enddo
      enddo
    enddo

    end subroutine ib7_mixflux

!-----------------------------------------------------------------------
!  subgrid TKE (w points):  removed inside buildings (once per step)

    subroutine ib7_tke(tke)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj
    implicit none
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: tke
    integer :: i,j,k

    if( nb.le.0 ) return
    !$omp parallel do default(shared) private(i,j,k)
    do k=1,kmx+1
      do j=1,nj
      do i=1,ni
        if( aw(i,j,k).gt.0.0 ) tke(i,j,k) = tke(i,j,k)*max( 0.0 , 1.0-aw(i,j,k) )
      enddo
      enddo
    enddo

    end subroutine ib7_tke

!-----------------------------------------------------------------------
!  wall drag (velocity relative to the buildings):  added to the large-
!  step tendencies;  implicit:  -r*urel/(1+r*dt)

    subroutine ib7_drag(ua,va,wa,uten,vten,wten)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj,top_cd,side_cd
    implicit none
    real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua
    real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va
    real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: wa
    real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: uten
    real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: vten
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wten
    integer :: i,j,k
    real :: ur,vr,wr,r

    if( nb.le.0 ) return
    if( top_cd.le.0.0 .and. side_cd.le.0.0 ) return

    !$omp parallel do default(shared) private(i,j,k,ur,vr,wr,r)
    do k=1,kmx
      do j=1,nj
      do i=1,ni+1
        if( duy(i,j,k).gt.0.0 .or. duz(i,j,k).gt.0.0 )then
          ur = ua(i,j,k)-ugr
          vr = 0.25*(va(i-1,j,k)+va(i,j,k)+va(i-1,j+1,k)+va(i,j+1,k))-vgr
          wr = 0.25*(wa(i-1,j,k)+wa(i,j,k)+wa(i-1,j,k+1)+wa(i,j,k+1))
          r = side_cd*sqrt(ur*ur+wr*wr)*duy(i,j,k) + top_cd*sqrt(ur*ur+vr*vr)*duz(i,j,k)
          uten(i,j,k) = uten(i,j,k) - r*ur/(1.0+r*dtcur)
        endif
      enddo
      enddo
      do j=1,nj+1
      do i=1,ni
        if( dvx(i,j,k).gt.0.0 .or. dvz(i,j,k).gt.0.0 )then
          vr = va(i,j,k)-vgr
          ur = 0.25*(ua(i,j-1,k)+ua(i+1,j-1,k)+ua(i,j,k)+ua(i+1,j,k))-ugr
          wr = 0.25*(wa(i,j-1,k)+wa(i,j,k)+wa(i,j-1,k+1)+wa(i,j,k+1))
          r = side_cd*sqrt(vr*vr+wr*wr)*dvx(i,j,k) + top_cd*sqrt(ur*ur+vr*vr)*dvz(i,j,k)
          vten(i,j,k) = vten(i,j,k) - r*vr/(1.0+r*dtcur)
        endif
      enddo
      enddo
    enddo

    IF( side_cd.gt.0.0 )THEN
      !$omp parallel do default(shared) private(i,j,k,ur,vr,wr,r)
      do k=2,kmx+1
      do j=1,nj
      do i=1,ni
        if( dwx(i,j,k).gt.0.0 .or. dwy(i,j,k).gt.0.0 )then
          wr = wa(i,j,k)
          ur = 0.25*(ua(i,j,k-1)+ua(i+1,j,k-1)+ua(i,j,k)+ua(i+1,j,k))-ugr
          vr = 0.25*(va(i,j,k-1)+va(i,j+1,k-1)+va(i,j,k)+va(i,j+1,k))-vgr
          r = side_cd*( sqrt(wr*wr+vr*vr)*dwx(i,j,k) + sqrt(wr*wr+ur*ur)*dwy(i,j,k) )
          wten(i,j,k) = wten(i,j,k) - r*wr/(1.0+r*dtcur)
        endif
      enddo
      enddo
      enddo
    ENDIF

    end subroutine ib7_drag

!-----------------------------------------------------------------------
!  solid fraction at scalar points (output 'bndy'):  overlap volume

    subroutine ib7_frac_s(xf,yf,sigmaf,dlx,dly,dum)
    use input, only : ib,ie,jb,je,kb,ke,nk,umove,vmove,wbc,sbc,minx,maxx,miny,maxy
    implicit none
    real, intent(in), dimension(ib:ie+1) :: xf
    real, intent(in), dimension(jb:je+1) :: yf
    real, intent(in), dimension(kb:ke+1) :: sigmaf
    double precision, intent(in) :: dlx,dly
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: dum
    integer :: n,i,j,k,ix,iy,nix,niy,mp
    double precision :: xc,yc,xlen,ylen
    real :: x1,x2,y1,y2,fz,fy,fx

    dum = 0.0
    xlen = dble(maxx-minx)
    ylen = dble(maxy-miny)
    nix = 0
    niy = 0
    if( wbc.eq.1 ) nix = 1
    if( sbc.eq.1 ) niy = 1
    do mp=1,npart
      n = pown(mp)
      xc = bxg(n) - dlx
      yc = byg(n) - dly
      if( nix.eq.1 ) xc = dble(minx) + modulo( xc-dble(minx) , xlen )
      if( niy.eq.1 ) yc = dble(miny) + modulo( yc-dble(miny) , ylen )
      do iy=-niy,niy
      do ix=-nix,nix
        x1 = sngl( xc + dble(ix)*xlen + dble(px1(mp)) )
        x2 = sngl( xc + dble(ix)*xlen + dble(px2(mp)) )
        y1 = sngl( yc + dble(iy)*ylen + dble(py1(mp)) )
        y2 = sngl( yc + dble(iy)*ylen + dble(py2(mp)) )
        do k=1,min(nk,kmx)
          fz = ovl(sigmaf(k),sigmaf(k+1),pz1(mp),pz2(mp))
          if( fz.le.0.0 ) cycle
          do j=jb,je
            fy = ovl(yf(j),yf(j+1),y1,y2)
            if( fy.le.0.0 ) cycle
            do i=ib,ie
              fx = ovl(xf(i),xf(i+1),x1,x2)
              if( fx.gt.0.0 ) dum(i,j,k) = min( 1.0 , dum(i,j,k)+fx*fy*fz )
            enddo
          enddo
        enddo
      enddo
      enddo
    enddo

    end subroutine ib7_frac_s

!-----------------------------------------------------------------------
!  damage state -> geometry:  0 intact (DOD 0-5), 1 roof removed (DOD 6),
!  2 two walls removed (DOD 7-8), 3 removed (DOD 9-10)

    integer function geo(d)
    implicit none
    integer, intent(in) :: d
    if( d.le.5 )then
      geo = 0
    elseif( d.eq.6 )then
      geo = 1
    elseif( d.le.8 )then
      geo = 2
    else
      geo = 3
    endif
    end function geo

!-----------------------------------------------------------------------
!  the parts (boxes) of all buildings, from their damage state.  Intact:
!  the body (to the eave), and the roof:  a gable of bns steps (one per
!  grid level, each as wide as the gable at its middle height), or, for
!  a flat roof, the body to the top.  Roof removed:  the four exterior
!  walls (thickness wthk) to the eave (flat roof:  the top less btr);
!  the walls normal to x run the full length in y.

    subroutine ib7_parts
    implicit none
    integer :: n,s,keep
    real :: hx,hy,t,zb,zt,ze,f,zlo,zhi,xw1,xw2

    npart = 0
    do n=1,nb
      hx = bhx(n)
      hy = bhy(n)
      zb = bz1(n)
      zt = bz1(n)+bhz(n)
      if( bhe(n).gt.0.0 )then
        ze = bz1(n)+bhe(n)
      else
        ze = zt-btr(n)
      endif
      select case( geo(dod(n)) )
      case( 0 )
        if( bhe(n).gt.0.0 )then
          call addp(n,-hx,hx,-hy,hy,zb,ze)
          do s=1,bns(n)
            zlo = ze+(zt-ze)*float(s-1)/float(bns(n))
            zhi = ze+(zt-ze)*float(s)/float(bns(n))
            f = 1.0-(float(s)-0.5)/float(bns(n))
            if( brdg(n).eq.1 )then
              call addp(n,-hx,hx,-hy*f,hy*f,zlo,zhi)
            else
              call addp(n,-hx*f,hx*f,-hy,hy,zlo,zhi)
            endif
          enddo
        else
          call addp(n,-hx,hx,-hy,hy,zb,zt)
        endif
      case( 1:2 )
        keep = 15-wrm(n)
        t = min( wthk , hx , hy )
        if( iand(keep,1).ne.0 ) call addp(n,-hx,-hx+t,-hy,hy,zb,ze)
        if( iand(keep,2).ne.0 ) call addp(n,hx-t,hx,-hy,hy,zb,ze)
        xw1 = -hx
        if( iand(keep,1).ne.0 ) xw1 = -hx+t
        xw2 = hx
        if( iand(keep,2).ne.0 ) xw2 = hx-t
        if( xw2.gt.xw1 )then
          if( iand(keep,4).ne.0 ) call addp(n,xw1,xw2,-hy,-hy+t,zb,ze)
          if( iand(keep,8).ne.0 ) call addp(n,xw1,xw2,hy-t,hy,zb,ze)
        endif
      case default
      end select
    enddo

    contains

      subroutine addp(n,a1,a2,b1,b2,c1,c2)
      implicit none
      integer, intent(in) :: n
      real, intent(in) :: a1,a2,b1,b2,c1,c2
      if( a2.le.a1 .or. b2.le.b1 .or. c2.le.c1 ) return
      npart = npart+1
      if( npart.gt.npmax )then
        print *,'  8100: ib7_parts:  too many parts ',npart,npmax
        call stopcm1
      endif
      pown(npart) = n
      px1(npart) = a1 ; px2(npart) = a2
      py1(npart) = b1 ; py2(npart) = b2
      pz1(npart) = c1 ; pz2(npart) = c2
      end subroutine addp

    end subroutine ib7_parts

!-----------------------------------------------------------------------
!  random numbers in (0,1) (processor 0;  Park and Miller 1988, portable)

    real function rnd()
    implicit none
    rngs = mod( 16807_8*rngs , 2147483647_8 )
    rnd = sngl( dble(rngs)/2147483647.0d0 )
    end function rnd

!-----------------------------------------------------------------------
!  index i in [lo,hi-1] with a(i) <= x < a(i+1) (clamped)

    integer function locate(a,lo,hi,x)
    implicit none
    integer, intent(in) :: lo,hi
    real, intent(in), dimension(lo:hi) :: a
    real, intent(in) :: x
    integer :: i1,i2,im
    i1 = lo
    i2 = hi
    do while( i2-i1.gt.1 )
      im = (i1+i2)/2
      if( a(im).le.x )then
        i1 = im
      else
        i2 = im
      endif
    enddo
    locate = i1
    end function locate

!-----------------------------------------------------------------------
!  damage:  thresholds, fragility parameters, wind samples, history,
!  random numbers, restart, log

    subroutine ib7_dmg_setup(sigmaf,dowr,outfile)
    use input, only : kb,ke,myid,dx,dtl,adapt_dt,irst,rstnum
#ifdef MPI
    use mpi
#endif
    implicit none
    real, intent(in), dimension(kb:ke+1) :: sigmaf
    logical, intent(in) :: dowr
    integer, intent(in) :: outfile
    integer :: n,i,d,s,nxs,nys,ierr,ios
    real :: ds,ax,ay
    logical :: there

    do i=1,3
      vthr(i) = thr_mph(i,ib_dmg_bound)*mph2ms
      if( ib_dmg_vthr(i).gt.0.0 ) vthr(i) = ib_dmg_vthr(i)
    enddo
    do d=1,9
      if( ib_frag_med(d).le.0.0 ) ib_frag_med(d) = exp(frag_lnmph(d))*mph2ms
      if( ib_frag_beta(d).le.0.0 ) ib_frag_beta(d) = frag_beta0(d)
    enddo

    ! samples:  a ring half a grid length outside the walls, points at
    ! most dx apart (corners included)
    allocate( soff(max(1,nb)) , scnt(max(1,nb)) , szs(max(1,nb)) , vpk(max(1,nb)) , qrn(max(1,nb)) )
    ds = 0.5*dx
    nsamp = 0
    do n=1,nb
      ax = bhx(n)+ds
      ay = bhy(n)+ds
      nxs = max( 1 , ceiling(2.0*ax/dx) )
      nys = max( 1 , ceiling(2.0*ay/dx) )
      soff(n) = nsamp
      scnt(n) = 2*(nxs+1)+2*(nys-1)
      nsamp = nsamp+scnt(n)
      szs(n) = bz1(n)+bhz(n)
      if( ib_dmg_z.gt.0.0 ) szs(n) = ib_dmg_z
    enddo
    allocate( sxo(max(1,nsamp)) , syo(max(1,nsamp)) , sbuf(2,max(1,nsamp)) , rbuf(2,max(1,nsamp)) )
    do n=1,nb
      ax = bhx(n)+ds
      ay = bhy(n)+ds
      nxs = max( 1 , ceiling(2.0*ax/dx) )
      nys = max( 1 , ceiling(2.0*ay/dx) )
      s = soff(n)
      do i=0,nxs
        s = s+1 ; sxo(s) = -ax+2.0*ax*float(i)/float(nxs) ; syo(s) = -ay
        s = s+1 ; sxo(s) = -ax+2.0*ax*float(i)/float(nxs) ; syo(s) =  ay
      enddo
      do i=1,nys-1
        s = s+1 ; sxo(s) = -ax ; syo(s) = -ay+2.0*ay*float(i)/float(nys)
        s = s+1 ; sxo(s) =  ax ; syo(s) = -ay+2.0*ay*float(i)/float(nys)
      enddo
    enddo

    ! history of the speeds (processor 0):  long enough for ib_dmg_tavg
    ! (four times that with adaptive time steps)
    nbuf = 1
    if( ib_dmg_wind.eq.2 )then
      nbuf = ceiling(ib_dmg_tavg/dtl)+2
      if( adapt_dt.eq.1 ) nbuf = 4*nbuf
    endif
    if( myid.eq.0 )then
      allocate( hbuf(nbuf,max(1,nsamp)) , hdt(nbuf) )
    else
      allocate( hbuf(1,1) , hdt(1) )
    endif
    hbuf = 0.0 ; hdt = 0.0 ; hptr = 0 ; htot = 0.0d0
    vpk = 0.0 ; qrn = 0.0

    ! one uniform random number per building (fragility curves)
    rngs = mod( abs(int(ib_dmg_seed,8)) , 2147483646_8 )+1
    do n=1,nb
      qrn(n) = rnd()
    enddo

    if( irst.eq.1 ) call ib7_rst_read(rstnum)

    if( myid.eq.0 )then
      inquire(file='ib7_damage.txt',exist=there)
      if( irst.eq.1 .and. there )then
        open(unit=122,file='ib7_damage.txt',status='old',position='append',iostat=ios)
      else
        open(unit=122,file='ib7_damage.txt',status='replace',iostat=ios)
        write(122,'(a)') '# time (s), building, DOD before, DOD after, wind (m/s), largest wind (m/s), '//  &
                         'wind direction (deg, from), walls removed (W E S N)'
      endif
      if( ios.ne.0 )then
        print *,'  8101: cannot open ib7_damage.txt'
        call stopcm1
      endif
    endif

    if( dowr )then
      write(outfile,*)
      write(outfile,*) '  building damage:  ib_damage = ',ib_damage,',  samples = ',nsamp,',  history = ',nbuf
      write(outfile,'(a,3f8.2)') '     thresholds for DOD 6, 7, 9 (m/s):  ',vthr
      write(outfile,'(a,9f7.2)') '     fragility medians (m/s):  ',ib_frag_med
      write(outfile,'(a,9f7.2)') '     fragility dispersions:    ',ib_frag_beta
      write(outfile,*)
    endif

    end subroutine ib7_dmg_setup

!-----------------------------------------------------------------------
!  damage, once per time step (before ib7_update):  the wind at the
!  samples (ua, va:  the end of the last step), the damage state, the
!  parts (dlx,dly:  domain location now;  dt:  the step)

    subroutine ib7_damage(ua,va,xh,yh,xf,yf,sigma,dlx,dly,dt,mtime)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,myid,wbc,sbc,minx,maxx,miny,maxy,umove,vmove
#ifdef MPI
    use mpi
#endif
    implicit none
    real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua
    real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(jb:je) :: yh
    real, intent(in), dimension(ib:ie+1) :: xf
    real, intent(in), dimension(jb:je+1) :: yf
    real, intent(in), dimension(kb:ke) :: sigma
    double precision, intent(in) :: dlx,dly,mtime
    real, intent(in) :: dt

    integer :: n,s,i,j,k,kk,nix,niy,nchg,dnew,dold,ierr,wx,wy,m
    double precision :: xlen,ylen,xc,yc,xd,yd
    real :: x,y,z,wxi,wyi,wz,uu,vv,v,vm,acc,tw,w,pn,p,um,vmn,dir
    character(len=4) :: wstr

    if( ib_damage.le.0 .or. nb.le.0 ) return

    xlen = dble(maxx-minx)
    ylen = dble(maxy-miny)
    nix = 0
    niy = 0
    if( wbc.eq.1 ) nix = 1
    if( sbc.eq.1 ) niy = 1

    ! ground-relative wind at the samples in this processor's domain
    sbuf = 0.0
    DO n=1,nb
      if( dod(n).ge.9 ) cycle
      xc = bxg(n)-dlx
      yc = byg(n)-dly
      z = szs(n)
      if( z.le.sigma(1) )then
        k = 1
        wz = 0.0
      else
        k = locate(sigma(1:nk),1,nk,z)
        wz = min( 1.0 , (z-sigma(k))/(sigma(k+1)-sigma(k)) )
      endif
      kk = min(k+1,nk)
      do s=soff(n)+1,soff(n)+scnt(n)
        xd = xc+dble(sxo(s))
        yd = yc+dble(syo(s))
        if( nix.eq.1 ) xd = dble(minx) + modulo( xd-dble(minx) , xlen )
        if( niy.eq.1 ) yd = dble(miny) + modulo( yd-dble(miny) , ylen )
        x = sngl(xd)
        y = sngl(yd)
        if( x.ge.xf(1) .and. x.lt.xf(ni+1) .and. y.ge.yf(1) .and. y.lt.yf(nj+1) )then
          ! u:  (xf, yh, sigma)
          i = locate(xf(1:ni+1),1,ni+1,x)
          j = locate(yh(0:nj+1),0,nj+1,y)
          wxi = (x-xf(i))/(xf(i+1)-xf(i))
          wyi = (y-yh(j))/(yh(j+1)-yh(j))
          uu = (1.0-wz)*( (1.0-wyi)*((1.0-wxi)*ua(i,j  ,k )+wxi*ua(i+1,j  ,k ))       &
                         +     wyi *((1.0-wxi)*ua(i,j+1,k )+wxi*ua(i+1,j+1,k )) )     &
              +     wz *( (1.0-wyi)*((1.0-wxi)*ua(i,j  ,kk)+wxi*ua(i+1,j  ,kk))       &
                         +     wyi *((1.0-wxi)*ua(i,j+1,kk)+wxi*ua(i+1,j+1,kk)) )
          ! v:  (xh, yf, sigma)
          i = locate(xh(0:ni+1),0,ni+1,x)
          j = locate(yf(1:nj+1),1,nj+1,y)
          wxi = (x-xh(i))/(xh(i+1)-xh(i))
          wyi = (y-yf(j))/(yf(j+1)-yf(j))
          vv = (1.0-wz)*( (1.0-wyi)*((1.0-wxi)*va(i,j  ,k )+wxi*va(i+1,j  ,k ))       &
                         +     wyi *((1.0-wxi)*va(i,j+1,k )+wxi*va(i+1,j+1,k )) )     &
              +     wz *( (1.0-wyi)*((1.0-wxi)*va(i,j  ,kk)+wxi*va(i+1,j  ,kk))       &
                         +     wyi *((1.0-wxi)*va(i,j+1,kk)+wxi*va(i+1,j+1,kk)) )
          sbuf(1,s) = uu+umove
          sbuf(2,s) = vv+vmove
        endif
      enddo
    ENDDO
#ifdef MPI
    call MPI_REDUCE(sbuf,rbuf,2*max(1,nsamp),MPI_REAL,MPI_SUM,0,MPI_COMM_WORLD,ierr)
#else
    rbuf = sbuf
#endif

    ! processor 0:  the wind of each building, the damage state
    nchg = 0
    IF( myid.eq.0 )THEN
      if( ib_dmg_wind.eq.2 )then
        hptr = mod(hptr,nbuf)+1
        hdt(hptr) = dt
        htot = htot+dble(dt)
        do s=1,nsamp
          hbuf(hptr,s) = sqrt( rbuf(1,s)**2 + rbuf(2,s)**2 )
        enddo
      endif
      bldg:  DO n=1,nb
        if( dod(n).ge.9 ) cycle
        ! before ib_dmg_tstart:  the history only (the largest wind counts
        ! from ib_dmg_tstart on)
        if( mtime.lt.dble(ib_dmg_tstart)-1.0d-6 ) exit bldg
        if( ib_dmg_wind.eq.2 .and. htot.lt.dble(ib_dmg_tavg)-1.0d-6 ) cycle
        vm = 0.0
        do s=soff(n)+1,soff(n)+scnt(n)
          if( ib_dmg_wind.eq.1 )then
            v = sqrt( rbuf(1,s)**2 + rbuf(2,s)**2 )
          else
            ! mean over the last ib_dmg_tavg seconds
            acc = 0.0
            tw = 0.0
            i = hptr
            do m=1,nbuf
              w = min( hdt(i) , ib_dmg_tavg-tw )
              acc = acc+w*hbuf(i,s)
              tw = tw+w
              if( tw.ge.ib_dmg_tavg*(1.0-1.0e-6) ) exit
              i = i-1
              if( i.lt.1 ) i = nbuf
            enddo
            v = acc/max(1.0e-20,tw)
          endif
          vm = max( vm , v )
        enddo
        vpk(n) = max( vpk(n) , vm )
        dold = dod(n)
        dnew = dold
        if( ib_damage.eq.1 )then
          if( vpk(n).ge.vthr(1) ) dnew = max(dnew,6)
          if( vpk(n).ge.vthr(2) ) dnew = max(dnew,7)
          if( vpk(n).ge.vthr(3) ) dnew = max(dnew,9)
        elseif( vpk(n).gt.0.0 )then
          ! largest d with P(DOD >= d | vpk) >= q (nested:  P nonincreasing in d)
          pn = 1.0
          do i=1,9
            p = 0.5*erfc( -log(vpk(n)/ib_frag_med(i))/(ib_frag_beta(i)*sqrt(2.0)) )
            pn = min( pn , p )
            if( pn.ge.qrn(n) ) dnew = max(dnew,i)
          enddo
        endif
        if( dnew.le.dold ) cycle
        ! mean wind over the samples (direction;  walls)
        um = 0.0
        vmn = 0.0
        do s=soff(n)+1,soff(n)+scnt(n)
          um = um+rbuf(1,s)
          vmn = vmn+rbuf(2,s)
        enddo
        um = um/float(scnt(n))
        vmn = vmn/float(scnt(n))
        if( geo(dnew).eq.2 .and. geo(dold).lt.2 )then
          ! windward walls:  west if the wind blows toward +x, south if +y
          wx = 2
          if( um.ge.0.0 ) wx = 1
          wy = 8
          if( vmn.ge.0.0 ) wy = 4
          if( ib_dod7_walls.eq.1 )then
            wrm(n) = wx+wy
          elseif( ib_dod7_walls.eq.2 )then
            wrm(n) = (3-wx)+(12-wy)
          else
            ! a random adjacent pair:  0 west+south, 1 west+north, 2 east+south, 3 east+north
            i = min( 3 , int(4.0*rnd()) )
            wrm(n) = (1+i/2) + 4*(1+mod(i,2))
          endif
        endif
        if( dnew.eq.9 .and. ib_damage.eq.2 )then
          if( rnd().lt.ib_frag_p10 ) dnew = 10
        endif
        dir = 0.0
        if( um.ne.0.0 .or. vmn.ne.0.0 ) dir = modulo( 57.29578*atan2(-um,-vmn) , 360.0 )
        wstr = '----'
        if( iand(wrm(n),1).ne.0 ) wstr(1:1) = 'W'
        if( iand(wrm(n),2).ne.0 ) wstr(2:2) = 'E'
        if( iand(wrm(n),4).ne.0 ) wstr(3:3) = 'S'
        if( iand(wrm(n),8).ne.0 ) wstr(4:4) = 'N'
        if( geo(dnew).ge.3 ) wstr = 'WESN'
        if( geo(dnew).eq.1 ) wstr = '----'
        write(122,'(f12.3,i8,2i4,3f9.2,2x,a)') mtime,n,dold,dnew,vm,vpk(n),dir,wstr
        dod(n) = dnew
        nchg = nchg+1
      ENDDO  bldg
      if( nchg.gt.0 ) flush(122)
    ENDIF

#ifdef MPI
    call MPI_BCAST(nchg,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    if( nchg.gt.0 )then
      call MPI_BCAST(dod,nb,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(wrm,nb,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    endif
#endif
    if( nchg.gt.0 ) call ib7_parts

    end subroutine ib7_damage

!-----------------------------------------------------------------------
!  restart file of the damage state (processor 0)

    subroutine ib7_rst_write(nrst)
    use input, only : myid
    implicit none
    integer, intent(in) :: nrst
    character(len=64) :: fname
    integer :: ios

    if( ib_damage.le.0 .or. nb.le.0 .or. myid.ne.0 ) return
    fname = 'cm1rst_XXXXXX_ib7.dat'
    write(fname(8:13),'(i6.6)') nrst
    open(unit=123,file=trim(fname),form='unformatted',access='stream',status='replace',iostat=ios)
    if( ios.ne.0 )then
      print *,'  8102: error opening ',trim(fname)
      call stopcm1
    endif
    write(123) 20261206,nb,nsamp,nbuf
    write(123) dod(1:nb),wrm(1:nb),vpk(1:nb),qrn(1:nb),rngs,hptr,htot
    write(123) hdt,hbuf
    close(unit=123)
    print *,'  wrote ',trim(fname)

    end subroutine ib7_rst_write

    subroutine ib7_rst_read(nrst)
    use input, only : myid
#ifdef MPI
    use mpi
#endif
    implicit none
    integer, intent(in) :: nrst
    character(len=64) :: fname
    integer :: ios,iv,n1,n2,n3,ierr
    logical :: fresh

    fresh = .false.
    if( myid.eq.0 )then
      fname = 'cm1rst_XXXXXX_ib7.dat'
      write(fname(8:13),'(i6.6)') nrst
      open(unit=123,file=trim(fname),form='unformatted',access='stream',status='old',iostat=ios)
      if( ios.ne.0 )then
        ! a restart of a run without damage:  start the damage now
        print *
        print *,'  note:  no ',trim(fname),':  buildings start intact, with no wind history '
        print *
        fresh = .true.
      endif
    endif
#ifdef MPI
    call MPI_BCAST(fresh,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
#endif
    if( fresh ) return
    if( myid.eq.0 )then
      read(123) iv,n1,n2,n3
      if( iv.ne.20261206 .or. n1.ne.nb .or. n2.ne.nsamp .or. n3.ne.nbuf )then
        print *,'  8104: ',trim(fname),' does not match:  ',iv,n1,n2,n3,' vs ',nb,nsamp,nbuf
        call stopcm1
      endif
      read(123) dod(1:nb),wrm(1:nb),vpk(1:nb),qrn(1:nb),rngs,hptr,htot
      read(123) hdt,hbuf
      close(unit=123)
      print *,'  read ',trim(fname)
    endif
#ifdef MPI
    call MPI_BCAST(dod,nb,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(wrm,nb,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
#endif

    end subroutine ib7_rst_read

  end module ib7_module
