  MODULE heatsrc_module

!-----------------------------------------------------------------------
!  Prescribed heat sources and sinks:  a theta tendency (K/s) added to the
!  pre-Runge-Kutta tendency (solve1.F), with a fixed shape in space and a
!  trapezoidal ramp in time.  Up to heat_nmax sources:
!
!    namelist &heat_params (in namelist.input, optional), one value per
!    source (index n = 1 .. heat_nmax);  a source with heat_amp = 0 is off
!
!      heat_amp(n)    amplitude (K/s);  negative = cooling
!      heat_xc(n), heat_yc(n)   horizontal centre (m)
!      heat_zc(n)     vertical centre (m above ground)
!      heat_rad(n)    horizontal radius (m)
!      heat_depth(n)  vertical scale (m):  half-depth (heat_vshape = 1) or
!                     e-folding depth (heat_vshape = 2)
!      heat_t1(n) .. heat_t4(n)   times (s):  off before t1, ramps up
!                     linearly to full amplitude at t2, full until t3,
!                     ramps down to zero at t4, off from t4
!      heat_hshape(n) 1 = circular:  1 - r**2/rad**2, r = distance from
!                         (xc,yc)  (default)
!                     2 = line, uniform in y:  1 - (x-xc)**2/rad**2
!                     (zero outside)
!      heat_vshape(n) 1 = parabola:  1 - (z-zc)**2/depth**2 (zero outside)
!                         (default)
!                     2 = exponential:  exp( -(z/depth - zc/depth) ), at
!                         every level (eg Khain et al. 2004:  zc = depth =
!                         500 m)
!      heat_frame(n)  0 = fixed relative to the domain (moves with it when
!                         imove = 1)  (default)
!                     1 = fixed to the ground:  (xc,yc) are the domain
!                         coordinates at the start of the run
!                         (x_domain = xc - domainlocx)
!
!    z is the height above the ground (zh - zs).
!
!  The file toy.input, if it is in the run directory, is read too:  its
!  namelist &toyparms (the heat sources of Flournoy and Rasmussen 2023,
!  MWR 151, 2179-2203, in the format of the CM1 r19.5 code:  warm, warm0, warm1,
!  cold, each with amp, xc, yc, zc, rad, depth, time, time2, time3,
!  time4) is added as circular/parabolic, domain-relative sources after
!  the &heat_params ones.
!
!  With output_thbudget = 1 the heating is written as td_heat.  No state,
!  so restarts need nothing.
!-----------------------------------------------------------------------

  implicit none

  private
  public :: heat_params_read,heat_apply,heat_on,heat_locx,heat_locy

  ! domain displacement since the start (cm1.F domainlocx,domainlocy),
  ! set by cm1.F before solve1, for ground-relative sources
  double precision :: heat_locx = 0.0d0, heat_locy = 0.0d0

  integer, parameter :: heat_nmax = 10

  ! sources in use (from &heat_params, then toy.input)
  integer :: nsrc = 0
  real, dimension(heat_nmax+4) :: s_amp,s_xc,s_yc,s_zc,s_rad,s_depth,s_t1,s_t2,s_t3,s_t4
  integer, dimension(heat_nmax+4) :: s_hshape,s_vshape,s_frame

  logical :: heat_on = .false.

  CONTAINS

!-----------------------------------------------------------------------

  subroutine heat_params_read
  use input, only : myid,dowr,outfile
#ifdef MPI
  use mpi
#endif
  implicit none

  real, dimension(heat_nmax) :: heat_amp,heat_xc,heat_yc,heat_zc,heat_rad,heat_depth,  &
                                heat_t1,heat_t2,heat_t3,heat_t4
  integer, dimension(heat_nmax) :: heat_hshape,heat_vshape,heat_frame
  namelist /heat_params/ heat_amp,heat_xc,heat_yc,heat_zc,heat_rad,heat_depth,  &
                         heat_t1,heat_t2,heat_t3,heat_t4,heat_hshape,heat_vshape,heat_frame

  real :: warmamp,warmxc,warmyc,warmzc,warmrad,warmdepth,warmtime,warmtime2,warmtime3,warmtime4,  &
          warm0amp,warm0xc,warm0yc,warm0zc,warm0rad,warm0depth,warm0time,warm0time2,warm0time3,warm0time4,  &
          warm1amp,warm1xc,warm1yc,warm1zc,warm1rad,warm1depth,warm1time,warm1time2,warm1time3,warm1time4,  &
          coldamp,coldxc,coldyc,coldzc,coldrad,colddepth,coldtime,coldtime2,coldtime3,coldtime4
  namelist /toyparms/ warmamp,warmxc,warmyc,warmzc,warmrad,warmdepth,       &
                      warmtime,warmtime2,warmtime3,warmtime4,               &
                      warm0amp,warm0xc,warm0yc,warm0zc,warm0rad,warm0depth, &
                      warm0time,warm0time2,warm0time3,warm0time4,           &
                      warm1amp,warm1xc,warm1yc,warm1zc,warm1rad,warm1depth, &
                      warm1time,warm1time2,warm1time3,warm1time4,           &
                      coldamp,coldxc,coldyc,coldzc,coldrad,colddepth,       &
                      coldtime,coldtime2,coldtime3,coldtime4

  integer :: ierr,n,bad
  logical :: there

  heat_amp    = 0.0
  heat_xc     = 0.0
  heat_yc     = 0.0
  heat_zc     = 0.0
  heat_rad    = 1.0
  heat_depth  = 1.0
  heat_t1     = 0.0
  heat_t2     = 0.0
  heat_t3     = 0.0
  heat_t4     = 0.0
  heat_hshape = 1
  heat_vshape = 1
  heat_frame  = 0

  warmamp  = 0.0 ; warmxc  = 0.0 ; warmyc  = 0.0 ; warmzc  = 0.0 ; warmrad  = 1.0 ; warmdepth  = 1.0
  warmtime = 0.0 ; warmtime2 = 0.0 ; warmtime3 = 0.0 ; warmtime4 = 0.0
  warm0amp = 0.0 ; warm0xc = 0.0 ; warm0yc = 0.0 ; warm0zc = 0.0 ; warm0rad = 1.0 ; warm0depth = 1.0
  warm0time = 0.0 ; warm0time2 = 0.0 ; warm0time3 = 0.0 ; warm0time4 = 0.0
  warm1amp = 0.0 ; warm1xc = 0.0 ; warm1yc = 0.0 ; warm1zc = 0.0 ; warm1rad = 1.0 ; warm1depth = 1.0
  warm1time = 0.0 ; warm1time2 = 0.0 ; warm1time3 = 0.0 ; warm1time4 = 0.0
  coldamp  = 0.0 ; coldxc  = 0.0 ; coldyc  = 0.0 ; coldzc  = 0.0 ; coldrad  = 1.0 ; colddepth  = 1.0
  coldtime = 0.0 ; coldtime2 = 0.0 ; coldtime3 = 0.0 ; coldtime4 = 0.0

  nsrc = 0
  bad = 0

  IF( myid.eq.0 )THEN
    inquire(file='namelist.input',exist=there)
    if( there )then
      open(unit=20,file='namelist.input',form='formatted',status='old',action='read')
      read(20,nml=heat_params,iostat=ierr)
      if( ierr.gt.0 )then
        print *,'  error reading &heat_params in namelist.input'
        bad = 1
      endif
      close(unit=20)
    endif
    do n=1,heat_nmax
      if( heat_amp(n).ne.0.0 )then
        nsrc = nsrc + 1
        s_amp(nsrc)    = heat_amp(n)
        s_xc(nsrc)     = heat_xc(n)
        s_yc(nsrc)     = heat_yc(n)
        s_zc(nsrc)     = heat_zc(n)
        s_rad(nsrc)    = heat_rad(n)
        s_depth(nsrc)  = heat_depth(n)
        s_t1(nsrc)     = heat_t1(n)
        s_t2(nsrc)     = heat_t2(n)
        s_t3(nsrc)     = heat_t3(n)
        s_t4(nsrc)     = heat_t4(n)
        s_hshape(nsrc) = heat_hshape(n)
        s_vshape(nsrc) = heat_vshape(n)
        s_frame(nsrc)  = heat_frame(n)
      endif
    enddo

    inquire(file='toy.input',exist=there)
    if( there )then
      open(unit=20,file='toy.input',form='formatted',status='old',action='read')
      read(20,nml=toyparms,iostat=ierr)
      if( ierr.gt.0 )then
        print *,'  error reading &toyparms in toy.input'
        bad = 1
      endif
      close(unit=20)
      call add_toy(warmamp,warmxc,warmyc,warmzc,warmrad,warmdepth,warmtime,warmtime2,warmtime3,warmtime4)
      call add_toy(warm0amp,warm0xc,warm0yc,warm0zc,warm0rad,warm0depth,warm0time,warm0time2,warm0time3,warm0time4)
      call add_toy(warm1amp,warm1xc,warm1yc,warm1zc,warm1rad,warm1depth,warm1time,warm1time2,warm1time3,warm1time4)
      call add_toy(coldamp,coldxc,coldyc,coldzc,coldrad,colddepth,coldtime,coldtime2,coldtime3,coldtime4)
    endif

    do n=1,nsrc
      if( s_rad(n).le.0.0 .or. s_depth(n).le.0.0 .or.                         &
          s_t2(n).lt.s_t1(n) .or. s_t3(n).lt.s_t2(n) .or. s_t4(n).lt.s_t3(n) .or.  &
          s_hshape(n).lt.1 .or. s_hshape(n).gt.2 .or.                          &
          s_vshape(n).lt.1 .or. s_vshape(n).gt.2 .or.                          &
          s_frame(n).lt.0 .or. s_frame(n).gt.1 )then
        print *
        print *,'  heat source ',n,':  needs rad > 0, depth > 0, t1 <= t2 <= t3 <= t4, '
        print *,'  hshape = 1 or 2, vshape = 1 or 2, frame = 0 or 1 '
        print *,'  (got rad, depth = ',s_rad(n),s_depth(n),', times = ',s_t1(n),s_t2(n),s_t3(n),s_t4(n),  &
                ', hshape, vshape, frame = ',s_hshape(n),s_vshape(n),s_frame(n),')'
        print *
        bad = 1
      endif
    enddo
  ENDIF

#ifdef MPI
  call MPI_BCAST(bad     ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(nsrc    ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_amp   ,heat_nmax+4,MPI_REAL,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_xc    ,heat_nmax+4,MPI_REAL,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_yc    ,heat_nmax+4,MPI_REAL,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_zc    ,heat_nmax+4,MPI_REAL,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_rad   ,heat_nmax+4,MPI_REAL,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_depth ,heat_nmax+4,MPI_REAL,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_t1    ,heat_nmax+4,MPI_REAL,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_t2    ,heat_nmax+4,MPI_REAL,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_t3    ,heat_nmax+4,MPI_REAL,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_t4    ,heat_nmax+4,MPI_REAL,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_hshape,heat_nmax+4,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_vshape,heat_nmax+4,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  call MPI_BCAST(s_frame ,heat_nmax+4,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
#endif
  if( bad.ne.0 ) call stopcm1

  heat_on = ( nsrc.gt.0 )

  if( dowr .and. heat_on )then
    write(outfile,*)
    write(outfile,*) '  heat sources (&heat_params, toy.input):  ',nsrc
    do n=1,nsrc
      write(outfile,'(a,i3,a,es11.3,a,3f10.1,a,2f9.1,a,4f9.1,a,3i2)') '   ',n,':  amp ',s_amp(n),' K/s,  centre ',  &
            s_xc(n),s_yc(n),s_zc(n),',  rad/depth ',s_rad(n),s_depth(n),',  t ',s_t1(n),s_t2(n),s_t3(n),s_t4(n),  &
            ',  shape/frame ',s_hshape(n),s_vshape(n),s_frame(n)
    enddo
    write(outfile,*)
  endif

  CONTAINS

    subroutine add_toy(amp,xc,yc,zc,rad,depth,t1,t2,t3,t4)
    real, intent(in) :: amp,xc,yc,zc,rad,depth,t1,t2,t3,t4
    if( amp.ne.0.0 )then
      nsrc = nsrc + 1
      s_amp(nsrc)    = amp
      s_xc(nsrc)     = xc
      s_yc(nsrc)     = yc
      s_zc(nsrc)     = zc
      s_rad(nsrc)    = rad
      s_depth(nsrc)  = depth
      s_t1(nsrc)     = t1
      s_t2(nsrc)     = t2
      s_t3(nsrc)     = t3
      s_t4(nsrc)     = t4
      s_hshape(nsrc) = 1
      s_vshape(nsrc) = 1
      s_frame(nsrc)  = 0
    endif
    end subroutine add_toy

  end subroutine heat_params_read

!-----------------------------------------------------------------------
!  add the heating at time mtime to thten1;  with dotbud, also to
!  tdiag(td_heat)

  subroutine heat_apply(mtime,xh,yh,zh,zs,thten1,dotbud,tdiag)
  use input, only : ib,ie,jb,je,kb,ke,ni,nj,nk,ibdt,iedt,jbdt,jedt,kbdt,kedt,ntdiag,td_heat
  implicit none

  double precision, intent(in) :: mtime
  real, intent(in), dimension(ib:ie) :: xh
  real, intent(in), dimension(jb:je) :: yh
  real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
  real, intent(in), dimension(ib:ie,jb:je) :: zs
  real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: thten1
  logical, intent(in) :: dotbud
  real, intent(inout), dimension(ibdt:iedt,jbdt:jedt,kbdt:kedt,ntdiag) :: tdiag

  integer :: i,j,k,n
  real :: tmod,xc,yc,rr,zfac,zr,hfac,dxx,dyy
  real, dimension(ni) :: hx
  logical :: first

  first = .true.

  DO n=1,nsrc

    if( mtime.lt.dble(s_t1(n)) .or. mtime.ge.dble(s_t4(n)) ) cycle

    ! trapezoidal ramp in time
    if( mtime.lt.dble(s_t2(n)) )then
      tmod = (sngl(mtime)-s_t1(n))/(s_t2(n)-s_t1(n))
    elseif( mtime.lt.dble(s_t3(n)) )then
      tmod = 1.0
    else
      tmod = (s_t4(n)-sngl(mtime))/(s_t4(n)-s_t3(n))
    endif

    ! centre in domain coordinates
    xc = s_xc(n)
    yc = s_yc(n)
    if( s_frame(n).eq.1 )then
      xc = sngl( dble(s_xc(n)) - heat_locx )
      yc = sngl( dble(s_yc(n)) - heat_locy )
    endif
    rr = -1.0/(s_rad(n)*s_rad(n))
    zr = s_zc(n)/s_depth(n)

    if( dotbud .and. td_heat.ge.1 .and. first )then
      !$omp parallel do default(shared)  &
      !$omp private(i,j,k)
      do k=1,nk
      do j=1,nj
      do i=1,ni
        tdiag(i,j,k,td_heat) = thten1(i,j,k)
      enddo
      enddo
      enddo
      first = .false.
    endif

    !$omp parallel do default(shared)  &
    !$omp private(i,j,k,dxx,dyy,hfac,zfac,hx)
    do j=1,nj
      ! horizontal shape (zero outside)
      if( s_hshape(n).eq.2 )then
        do i=1,ni
          hx(i) = max( 0.0 , rr*(xh(i)-(xc-s_rad(n)))*(xh(i)-(xc+s_rad(n))) )
        enddo
      else
        dyy = yh(j)-yc
        do i=1,ni
          dxx = xh(i)-xc
          hx(i) = max( 0.0 , 1.0 + rr*(dxx*dxx+dyy*dyy) )
        enddo
      endif
      do k=1,nk
      do i=1,ni
        if( hx(i).gt.0.0 )then
          ! vertical shape (height above ground)
          if( s_vshape(n).eq.2 )then
            zfac = exp( -( (zh(i,j,k)-zs(i,j))/s_depth(n) - zr ) )
          else
            dxx = (zh(i,j,k)-zs(i,j)) - s_zc(n)
            zfac = max( 0.0 , 1.0 - dxx*dxx/(s_depth(n)*s_depth(n)) )
          endif
          thten1(i,j,k) = thten1(i,j,k) + s_amp(n)*hx(i)*zfac*tmod
        endif
      enddo
      enddo
    enddo

  ENDDO

  if( dotbud .and. td_heat.ge.1 )then
    if( first )then
      ! no source on:  zero heating
      !$omp parallel do default(shared)  &
      !$omp private(i,j,k)
      do k=1,nk
      do j=1,nj
      do i=1,ni
        tdiag(i,j,k,td_heat) = 0.0
      enddo
      enddo
      enddo
    else
      !$omp parallel do default(shared)  &
      !$omp private(i,j,k)
      do k=1,nk
      do j=1,nj
      do i=1,ni
        tdiag(i,j,k,td_heat) = thten1(i,j,k)-tdiag(i,j,k,td_heat)
      enddo
      enddo
      enddo
    endif
  endif

  end subroutine heat_apply

  END MODULE heatsrc_module
