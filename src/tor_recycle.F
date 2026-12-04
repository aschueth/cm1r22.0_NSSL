!-----------------------------------------------------------------------
!
!  tor_recycle_module:  circular eddy recycling and random ring
!  perturbations for tornado-vortex simulations (&torsim_params).
!
!  Ported from cm1r21.1.lqgtor (do_eddy_recycirc / init_eddy_recycle)
!  and cm1r21.1.lqgtorrand (circ_randp).
!
!  recycle_circ = 1:
!    Turbulence is captured in a ring of radius recycle_cap_loc_m and
!    re-injected in a ring of radius recycle_inj_loc_m (both
!    recycle_width_dx grid lengths wide, centered on the domain center,
!    below recycle_depth_m; &param18).  A point of the injection ring at
!    radius r and azimuth a takes the perturbation of the point of the
!    capture ring at radius r - recycle_inj_loc_m + recycle_cap_loc_m and
!    the same azimuth.  Perturbations are departures from an azimuthal
!    average (radial bins one grid length wide), averaged over the last
!    azav_window seconds at samples azav_sample_dt apart.  Radial and
!    tangential velocity perturbations are rotated to the injection
!    point's azimuth.  The injection-ring state is relaxed toward
!    (azimuthal mean at the injection radius + captured perturbation)
!    with time scale recycle_tscale_fac*dt.
!    Before recycle_spinup (model time, s) there is no recycling;
!    instead random perturbations of size recycle_prt_mag are added to
!    u, v, w, theta in the injection ring every step.
!
!  randcirc = 1..15  (no recycling):  random perturbations of size
!    randcirc_mag added every step in the injection ring to
!       1 u   2 v   3 w   4 th   5 uv   6 uw   7 uth   8 vw   9 vth
!      10 wth  11 uvw  12 uvth  13 uwth  14 vwth  15 uvwth
!
!  The azimuthal sums are done in 64-bit integers (fixed point), so the
!  result does not depend on the processor count; the averaging history
!  is kept on processor 0 and written to cm1rst_XXXXXX_tazav.dat with
!  each restart file.  Perturbations go from capture to injection points
!  by point-to-point messages between the processors that own them.
!
!-----------------------------------------------------------------------

  module tor_recycle_module

  use tornado_module, only : recycle_circ,recycle_tscale_fac,recycle_spinup,  &
                             recycle_prt_mag,recycle_wmean,azav_sample_dt,     &
                             azav_window,randcirc,randcirc_mag,tor_rand
  implicit none

  private
  public :: tor_recy_init,tor_recy_step,tor_recy_write,tor_randcirc

  integer, parameter :: vur=1, vut=2, vw=3, vth=4
  integer :: nv = 4, vqv = 0, vtk = 0      ! number of variables, indices
  integer :: krc = 1                       ! levels 1..krc are recycled
  integer :: irmax = 0                     ! largest radial bin used
  integer :: nb = 0                        ! number of bins used
  integer, allocatable :: binid(:)         ! bin (1..irmax) -> 1..nb, or 0
  integer, allocatable :: bincount(:)      ! points per bin (all processors)
  real :: xc, yc, dr, rin1, rin2, depth
  double precision :: sdt                  ! sampling interval (s)
  integer :: hl = 1                        ! history length (samples)
  integer :: nsamp = 0                     ! samples taken so far

  ! history of instantaneous azimuthal means (processor 0 only), and the
  ! time-averaged mean (all processors):  (nv,nb,krc[,hl])
  double precision, allocatable :: hist(:,:,:,:)
  real, allocatable :: amean(:,:,:)

  ! capture points on this processor, sorted by destination processor
  integer :: ncap = 0, nsp = 0
  integer, allocatable :: ci(:), cj(:), cb(:), sdest(:), soff(:)
  real, allocatable :: ccos(:), csin(:)
  ! injection points on this processor, sorted by source processor
  integer :: ninj = 0, nrp = 0
  integer, allocatable :: ii_(:), ij_(:), ib_(:), im_(:), rsrc(:), roff(:)
  real, allocatable :: icos(:), isin(:)
  real, allocatable :: sbuf(:,:), rbuf(:,:)

  double precision, parameter :: fxscale = 16777216.0d0   ! 2**24

  CONTAINS

!-----------------------------------------------------------------------
!  ring membership and depth taper

    logical function inring(x,y)
    real, intent(in) :: x,y
    real :: r
    r = sqrt( (x-xc)**2 + (y-yc)**2 )
    inring = ( r.ge.rin1 .and. r.le.rin2 )
    end function inring

    real function taper(z)
    real, intent(in) :: z
    taper = max( 0.0 , min( 1.0 , 1.0-(z-0.9*depth)/(0.1*depth) ) )
    end function taper

!-----------------------------------------------------------------------
!  geometry shared by tor_recy_init and tor_randcirc

    subroutine ring_geometry(zh)
    use input, only : ib,ie,jb,je,kb,ke,nk,centerx,centery,min_dx,maxz,  &
                      recycle_inj_loc_m,recycle_width_dx,recycle_depth_m
    implicit none
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
    integer :: k

    xc = centerx
    yc = centery
    dr = min_dx
    rin1 = recycle_inj_loc_m
    rin2 = recycle_inj_loc_m + recycle_width_dx*dr
    depth = min( recycle_depth_m , maxz )
    krc = 1
    do k=1,nk
      if( zh(1,1,k).le.depth ) krc = k
    enddo
    end subroutine ring_geometry

!-----------------------------------------------------------------------
!  random perturbations in the injection ring (sites 100+ and 110+ of
!  tor_rand).  flags:  u, v, w, th.

    subroutine ring_noise(mtime,flags,mag,site0,xh,xf,yh,yf,zh,zf,ua,va,wa,tha)
    use input, only : ib,ie,jb,je,kb,ke,myi1,myj1
    implicit none
    double precision, intent(in) :: mtime
    logical, intent(in), dimension(4) :: flags
    real, intent(in) :: mag
    integer, intent(in) :: site0
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(ib:ie+1) :: xf
    real, intent(in), dimension(jb:je) :: yh
    real, intent(in), dimension(jb:je+1) :: yf
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
    real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
    real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: ua
    real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: va
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wa
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: tha
    integer :: i,j,k,gi,gj
    real :: a

    ! (halo points too:  the values depend only on the global indices)
    do k=1,krc
      a = mag*taper(zh(1,1,k))
      do j=jb,je
      gj = myj1-1+j
      do i=ib,ie
        gi = myi1-1+i
        if( flags(1) .and. inring(xf(i),yh(j)) )   &
          ua(i,j,k) = ua(i,j,k) + a*(2.0*tor_rand(gi,gj,k,mtime,site0+1)-1.0)
        if( flags(2) .and. inring(xh(i),yf(j)) )   &
          va(i,j,k) = va(i,j,k) + a*(2.0*tor_rand(gi,gj,k,mtime,site0+2)-1.0)
        if( flags(4) .and. inring(xh(i),yh(j)) )   &
          tha(i,j,k) = tha(i,j,k) + a*(2.0*tor_rand(gi,gj,k,mtime,site0+4)-1.0)
      enddo
      enddo
    enddo
    if( flags(3) )then
      ! w:  interior w levels only (k = 1 is the surface)
      do k=2,krc
        a = mag*taper(zf(1,1,k))
        do j=jb,je
        gj = myj1-1+j
        do i=ib,ie
          gi = myi1-1+i
          if( inring(xh(i),yh(j)) )   &
            wa(i,j,k) = wa(i,j,k) + a*(2.0*tor_rand(gi,gj,k,mtime,site0+3)-1.0)
        enddo
        enddo
      enddo
    endif

    end subroutine ring_noise

!-----------------------------------------------------------------------
!  randcirc:  random perturbations every step, no recycling

    subroutine tor_randcirc(mtime,xh,xf,yh,yf,zh,zf,ua,va,wa,tha)
    use input, only : ib,ie,jb,je,kb,ke
    implicit none
    double precision, intent(in) :: mtime
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(ib:ie+1) :: xf
    real, intent(in), dimension(jb:je) :: yh
    real, intent(in), dimension(jb:je+1) :: yf
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
    real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
    real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: ua
    real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: va
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wa
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: tha
    logical, dimension(4) :: fl
    logical, save :: first = .true.

    if( first )then
      call ring_geometry(zh)
      first = .false.
    endif
    ! r21 numbering:  1..4 single variables, then pairs, triples, all
    select case( randcirc )
      case(1);  fl = (/ .true. ,.false.,.false.,.false./)
      case(2);  fl = (/ .false.,.true. ,.false.,.false./)
      case(3);  fl = (/ .false.,.false.,.true. ,.false./)
      case(4);  fl = (/ .false.,.false.,.false.,.true. /)
      case(5);  fl = (/ .true. ,.true. ,.false.,.false./)
      case(6);  fl = (/ .true. ,.false.,.true. ,.false./)
      case(7);  fl = (/ .true. ,.false.,.false.,.true. /)
      case(8);  fl = (/ .false.,.true. ,.true. ,.false./)
      case(9);  fl = (/ .false.,.true. ,.false.,.true. /)
      case(10); fl = (/ .false.,.false.,.true. ,.true. /)
      case(11); fl = (/ .true. ,.true. ,.true. ,.false./)
      case(12); fl = (/ .true. ,.true. ,.false.,.true. /)
      case(13); fl = (/ .true. ,.false.,.true. ,.true. /)
      case(14); fl = (/ .false.,.true. ,.true. ,.true. /)
      case default; fl = .true.
    end select
    call ring_noise(mtime,fl,randcirc_mag,110,xh,xf,yh,yf,zh,zf,ua,va,wa,tha)

    end subroutine tor_randcirc

!-----------------------------------------------------------------------
!  nearest index of a monotonic array

    integer function nearest(a,n,x)
    integer, intent(in) :: n
    real, intent(in) :: a(n),x
    integer :: lo,hi,mid
    lo = 1
    hi = n
    if( x.le.a(1) )then
      nearest = 1
      return
    endif
    if( x.ge.a(n) )then
      nearest = n
      return
    endif
    do while( hi-lo.gt.1 )
      mid = (lo+hi)/2
      if( a(mid).le.x )then
        lo = mid
      else
        hi = mid
      endif
    enddo
    nearest = lo
    if( abs(a(hi)-x).lt.abs(a(lo)-x) ) nearest = hi
    end function nearest

!-----------------------------------------------------------------------

    subroutine tor_recy_init(xh,yh,zh,xhref,yhref,dowr,outfile)
    use input, only : ib,ie,jb,je,kb,ke,ni,nj,nx,ny,ngxy,myid,numprocs,  &
                      nodex,myi1,myi2,myj1,myj2,imoist,iusetke,dtl,       &
                      minx,maxx,miny,maxy,irst,rstnum,adapt_dt,           &
                      recycle_inj_loc_m,recycle_cap_loc_m,recycle_width_dx, &
                      do_recycle_w,do_recycle_e,do_recycle_s,do_recycle_n
#ifdef MPI
    use mpi
#endif
    implicit none
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(jb:je) :: yh
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
    real, intent(in), dimension(1-ngxy:nx+ngxy+1) :: xhref,yhref
    logical, intent(in) :: dowr
    integer, intent(in) :: outfile

    integer :: i,j,p,gi,gj,gci,gcj,ir,pc,pi_,n,ierr
    integer, allocatable :: px(:),py(:),bnd(:,:),cnt(:),ptr(:),used(:)
    real :: x,y,r,rc,rmaxdom,cap1,cap2
    integer, allocatable :: lcount(:)

    call ring_geometry(zh)

    cap1 = recycle_cap_loc_m
    cap2 = recycle_cap_loc_m + recycle_width_dx*dr
    rmaxdom = min( xc-minx , maxx-xc , yc-miny , maxy-yc ) - dr

    if( do_recycle_w .or. do_recycle_e .or. do_recycle_s .or. do_recycle_n )then
      if(myid.eq.0) print *,'  8060: recycle_circ = 1 cannot be used with do_recycle_w/e/s/n '
      call stopcm1
    endif
    if( max(rin2,cap2).gt.rmaxdom )then
      if(myid.eq.0)then
        print *,'  8061: recycling rings extend beyond the domain: '
        print *,'    outer radius of the rings = ',max(rin2,cap2)
        print *,'    distance to the nearest lateral boundary (minus dx) = ',rmaxdom
      endif
      call stopcm1
    endif
    if( cap2.ge.rin1 .and. rin2.ge.cap1 )then
      if(myid.eq.0)then
        print *,'  8062: the capture and injection rings overlap: '
        print *,'    injection ',rin1,rin2,'   capture ',cap1,cap2
      endif
      call stopcm1
    endif

    ! variables
    nv = 4
    vqv = 0
    vtk = 0
    if( imoist.eq.1 )then
      nv = nv+1
      vqv = nv
    endif
    if( iusetke )then
      nv = nv+1
      vtk = nv
    endif

    ! sampling:  not more often than every time step
    sdt = max( dble(azav_sample_dt) , dble(dtl) )
    hl = max( 1 , nint( dble(azav_window)/sdt ) )

    !------------------------------------------------
    ! processor of each global column and row
    allocate( bnd(4,0:numprocs-1) )
#ifdef MPI
    call MPI_ALLGATHER( (/myi1,myi2,myj1,myj2/) ,4,MPI_INTEGER,bnd,4,MPI_INTEGER,MPI_COMM_WORLD,ierr)
#else
    bnd(:,0) = (/myi1,myi2,myj1,myj2/)
#endif
    allocate( px(nx) , py(ny) )
    do p=0,numprocs-1
      px(bnd(1,p):bnd(2,p)) = mod(p,nodex)
      py(bnd(3,p):bnd(4,p)) = p/nodex
    enddo

    !------------------------------------------------
    ! pass 1:  bins used, and number of capture/injection points per
    ! partner processor.  Every processor goes through all pairs in the
    ! same (global) order, so sender and receiver agree on the order.
    irmax = nint( max(rin2,cap2)/dr ) + 2
    allocate( used(irmax) )
    used = 0
    allocate( cnt(0:numprocs-1) , ptr(0:numprocs-1) )

    ! pass 1 counts, pass 2 fills
    ncap = 0
    ninj = 0
    cnt = 0
    ptr = 0
    call pairs(1)
    call build_lists
    call pairs(2)

    !------------------------------------------------
    ! points per bin, over the whole domain
    allocate( binid(irmax) )
    binid = 0
    nb = 0
    do ir=1,irmax
      if( used(ir).gt.0 )then
        nb = nb+1
        binid(ir) = nb
      endif
    enddo
    allocate( lcount(nb) , bincount(nb) )
    lcount = 0
    do j=1,nj
    do i=1,ni
      ir = nint( sqrt((xh(i)-xc)**2+(yh(j)-yc)**2)/dr ) + 1
      if( ir.le.irmax )then
        if( binid(ir).gt.0 ) lcount(binid(ir)) = lcount(binid(ir))+1
      endif
    enddo
    enddo
#ifdef MPI
    call MPI_ALLREDUCE(lcount,bincount,nb,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
#else
    bincount = lcount
#endif
    do i=1,nb
      if( bincount(i).eq.0 )then
        if(myid.eq.0) print *,'  8063: empty radial bin in the recycling rings '
        call stopcm1
      endif
    enddo
    ! the injection/capture bin numbers -> compact bins
    do i=1,ncap
      cb(i) = binid(cb(i))
    enddo
    do i=1,ninj
      ib_(i) = binid(ib_(i))
    enddo

    allocate( amean(nv,nb,krc) )
    amean = 0.0
    allocate( sbuf(nv*krc,max(1,ncap)) , rbuf(nv*krc,max(1,ninj)) )
    sbuf = 0.0
    rbuf = 0.0

    nsamp = 0
    if( myid.eq.0 )then
      allocate( hist(nv,nb,krc,hl) )
      hist = 0.0d0
      if( irst.eq.1 ) call read_tazav(rstnum)
      call hist_mean
    endif
#ifdef MPI
    call MPI_BCAST(nsamp,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(amean,nv*nb*krc,MPI_REAL,0,MPI_COMM_WORLD,ierr)
#endif

    if( dowr )then
      write(outfile,*)
      write(outfile,*) '  circular eddy recycling (tor_recycle.F):'
      write(outfile,*) '    center x,y          = ',xc,yc
      write(outfile,*) '    injection ring      = ',rin1,rin2
      write(outfile,*) '    capture ring        = ',cap1,cap2
      write(outfile,*) '    levels 1..krc, krc  = ',krc,'  (depth ',depth,')'
      write(outfile,*) '    variables nv        = ',nv,'  (qv ',vqv,', tke ',vtk,')'
      write(outfile,*) '    radial bins used    = ',nb,' of ',irmax
      write(outfile,*) '    sample every (s)    = ',sdt,',  samples kept = ',hl
      write(outfile,*) '    samples so far      = ',nsamp
      write(outfile,*) '    w mean              = ',recycle_wmean,'  (0 = zero)'
      write(outfile,*) '    relaxation time     = ',recycle_tscale_fac,' * dt'
      write(outfile,*) '    spin-up noise until = ',recycle_spinup,' s, size ',recycle_prt_mag
      write(outfile,*)
      if( adapt_dt.eq.1 ) write(outfile,*) '    (adapt_dt:  the window is ',hl,' samples, at least ',azav_window,' s)'
    endif
    if( myid.eq.0 ) print *,'  tor_recy_init:  capture/injection pairs set up '
    deallocate( px , py , bnd , cnt , ptr , used , lcount )

    CONTAINS

      ! go through every injection point of the domain.  Its record goes
      ! to the owner (mode 1), and, when the cell is on the west or south
      ! edge of the owner's subdomain, also to the processor to the west
      ! (mode 2:  u at that processor's face ni+1, which it updates too)
      ! or to the south (mode 3:  v at face nj+1).
      subroutine pairs(pass)
      integer, intent(in) :: pass
      integer :: me,nr,m,rr(3),rm(3)
      me = myid
      do gj=1,ny
      do gi=1,nx
        x = xhref(gi)-xc
        y = yhref(gj)-yc
        r = sqrt(x*x+y*y)
        if( r.ge.rin1 .and. r.le.rin2 )then
          rc = r - recycle_inj_loc_m + recycle_cap_loc_m
          gci = nearest(xhref(1:nx),nx,xc+rc*x/r)
          gcj = nearest(yhref(1:ny),ny,yc+rc*y/r)
          pi_ = py(gj)*nodex + px(gi)          ! owner of the injection point
          pc  = py(gcj)*nodex + px(gci)        ! owner of the capture point
          nr = 1
          rr(1) = pi_
          rm(1) = 1
          if( gi.gt.1 )then
            if( py(gj)*nodex+px(gi-1).ne.pi_ )then
              nr = nr+1
              rr(nr) = py(gj)*nodex+px(gi-1)
              rm(nr) = 2
            endif
          endif
          if( gj.gt.1 )then
            if( py(gj-1)*nodex+px(gi).ne.pi_ )then
              nr = nr+1
              rr(nr) = py(gj-1)*nodex+px(gi)
              rm(nr) = 3
            endif
          endif
          if( pass.eq.1 )then
            used( nint(r/dr)+1 ) = 1
            used( nint(sqrt((xhref(gci)-xc)**2+(yhref(gcj)-yc)**2)/dr)+1 ) = 1
          endif
          do m=1,nr
            if( pass.eq.1 )then
              if( pc.eq.me )then
                ncap = ncap+1
                ptr(rr(m)) = ptr(rr(m))+1        ! sends to rr(m)
              endif
              if( rr(m).eq.me )then
                ninj = ninj+1
                cnt(pc) = cnt(pc)+1              ! receives from pc
              endif
            else
              if( pc.eq.me )then
                ptr(rr(m)) = ptr(rr(m))+1
                ci(ptr(rr(m))) = gci-myi1+1
                cj(ptr(rr(m))) = gcj-myj1+1
                cb(ptr(rr(m))) = nint(sqrt((xhref(gci)-xc)**2+(yhref(gcj)-yc)**2)/dr)+1
                rc = sqrt((xhref(gci)-xc)**2+(yhref(gcj)-yc)**2)
                ccos(ptr(rr(m))) = (xhref(gci)-xc)/rc
                csin(ptr(rr(m))) = (yhref(gcj)-yc)/rc
              endif
              if( rr(m).eq.me )then
                cnt(pc) = cnt(pc)+1
                ii_(cnt(pc)) = gi-myi1+1
                ij_(cnt(pc)) = gj-myj1+1
                ib_(cnt(pc)) = nint(r/dr)+1
                im_(cnt(pc)) = rm(m)
                icos(cnt(pc)) = x/r
                isin(cnt(pc)) = y/r
              endif
            endif
          enddo
        endif
      enddo
      enddo
      end subroutine pairs

      ! after pass 1:  partners, offsets, and arrays
      subroutine build_lists
      integer :: q,m
      nsp = count( ptr.gt.0 )
      nrp = count( cnt.gt.0 )
      allocate( sdest(nsp) , soff(nsp+1) , rsrc(nrp) , roff(nrp+1) )
      allocate( ci(max(1,ncap)),cj(max(1,ncap)),cb(max(1,ncap)),ccos(max(1,ncap)),csin(max(1,ncap)) )
      allocate( ii_(max(1,ninj)),ij_(max(1,ninj)),ib_(max(1,ninj)),im_(max(1,ninj)),icos(max(1,ninj)),isin(max(1,ninj)) )
      ! offsets:  ptr(q) / cnt(q) become the position before the first
      ! point of partner q
      m = 0
      soff(1) = 0
      do q=0,numprocs-1
        if( ptr(q).gt.0 )then
          m = m+1
          sdest(m) = q
          soff(m+1) = soff(m)+ptr(q)
          ptr(q) = soff(m)
        endif
      enddo
      m = 0
      roff(1) = 0
      do q=0,numprocs-1
        if( cnt(q).gt.0 )then
          m = m+1
          rsrc(m) = q
          roff(m+1) = roff(m)+cnt(q)
          cnt(q) = roff(m)
        endif
      enddo
      end subroutine build_lists

    end subroutine tor_recy_init

!-----------------------------------------------------------------------
!  time average of the history (processor 0), in slot order

    subroutine hist_mean
    implicit none
    integer :: m,nf
    double precision, allocatable :: s(:,:,:)
    nf = min(nsamp,hl)
    amean = 0.0
    if( nf.eq.0 ) return
    allocate( s(nv,nb,krc) )
    s = 0.0d0
    do m=1,nf
      s = s + hist(:,:,:,m)
    enddo
    amean = sngl( s/dble(nf) )
    if( recycle_wmean.eq.0 ) amean(vw,:,:) = 0.0
    deallocate( s )
    end subroutine hist_mean

!-----------------------------------------------------------------------
!  one sample of the azimuthal average

    subroutine azav_sample(xh,yh,ua,va,wa,tha,qa,tkea)
    use input, only : ib,ie,jb,je,kb,ke,ibm,iem,jbm,jem,kbm,kem,numq,      &
                      ibt,iet,jbt,jet,kbt,ket,ni,nj,myid,nqv,umove,vmove
#ifdef MPI
    use mpi
#endif
    implicit none
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(jb:je) :: yh
    real, intent(in), dimension(ib:ie+1,jb:je,kb:ke) :: ua
    real, intent(in), dimension(ib:ie,jb:je+1,kb:ke) :: va
    real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: wa
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: tha
    real, intent(in), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qa
    real, intent(in), dimension(ibt:iet,jbt:jet,kbt:ket) :: tkea
    integer :: i,j,k,ir,b,slot,ierr
    real :: x,y,r,cs,sn,us,vs
    integer(kind=8), allocatable :: ls(:,:,:),gs(:,:,:)

    allocate( ls(nv,nb,krc) , gs(nv,nb,krc) )
    ls = 0
    do j=1,nj
    do i=1,ni
      x = xh(i)-xc
      y = yh(j)-yc
      r = sqrt(x*x+y*y)
      ir = nint(r/dr)+1
      if( ir.gt.irmax ) cycle
      b = binid(ir)
      if( b.eq.0 ) cycle
      if( r.gt.1.0e-6 )then
        cs = x/r
        sn = y/r
      else
        cs = 1.0
        sn = 0.0
      endif
      do k=1,krc
        us = 0.5*(ua(i,j,k)+ua(i+1,j,k)) + umove
        vs = 0.5*(va(i,j,k)+va(i,j+1,k)) + vmove
        ls(vur,b,k) = ls(vur,b,k) + fx( us*cs+vs*sn )
        ls(vut,b,k) = ls(vut,b,k) + fx(-us*sn+vs*cs )
        ls(vw ,b,k) = ls(vw ,b,k) + fx( wa(i,j,k) )
        ls(vth,b,k) = ls(vth,b,k) + fx( tha(i,j,k) )
        if( vqv.gt.0 ) ls(vqv,b,k) = ls(vqv,b,k) + fx( qa(i,j,k,nqv) )
        if( vtk.gt.0 ) ls(vtk,b,k) = ls(vtk,b,k) + fx( tkea(i,j,k) )
      enddo
    enddo
    enddo

#ifdef MPI
    call MPI_REDUCE(ls,gs,nv*nb*krc,MPI_INTEGER8,MPI_SUM,0,MPI_COMM_WORLD,ierr)
#else
    gs = ls
#endif
    if( myid.eq.0 )then
      slot = mod(nsamp,hl)+1
      do k=1,krc
      do b=1,nb
        hist(:,b,k,slot) = dble(gs(:,b,k))/(fxscale*dble(bincount(b)))
      enddo
      enddo
    endif
    nsamp = nsamp+1
    if( myid.eq.0 ) call hist_mean
#ifdef MPI
    call MPI_BCAST(amean,nv*nb*krc,MPI_REAL,0,MPI_COMM_WORLD,ierr)
#endif
    deallocate( ls , gs )

    CONTAINS
      integer(kind=8) function fx(v)
      real, intent(in) :: v
      fx = nint( dble(v)*fxscale , 8 )
      end function fx

    end subroutine azav_sample

!-----------------------------------------------------------------------
!  called once per time step from solve1 (after the other tendencies)

    subroutine tor_recy_step(mtime,dt,adtlast,xh,xf,yh,yf,zh,zf,       &
                             ua,va,wa,tha,qa,tkea,                      &
                             uten1,vten1,wten1,thten1,qten,tketen)
    use input, only : ib,ie,jb,je,kb,ke,ibm,iem,jbm,jem,kbm,kem,numq,      &
                      ibt,iet,jbt,jet,kbt,ket,myid,nqv,umove,vmove,adapt_dt
#ifdef MPI
    use mpi
#endif
    implicit none
    double precision, intent(in) :: mtime,adtlast
    real, intent(in) :: dt
    real, intent(in), dimension(ib:ie) :: xh
    real, intent(in), dimension(ib:ie+1) :: xf
    real, intent(in), dimension(jb:je) :: yh
    real, intent(in), dimension(jb:je+1) :: yf
    real, intent(in), dimension(ib:ie,jb:je,kb:ke) :: zh
    real, intent(in), dimension(ib:ie,jb:je,kb:ke+1) :: zf
    real, intent(inout), dimension(ib:ie+1,jb:je,kb:ke) :: ua,uten1
    real, intent(inout), dimension(ib:ie,jb:je+1,kb:ke) :: va,vten1
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke+1) :: wa,wten1
    real, intent(inout), dimension(ib:ie,jb:je,kb:ke) :: tha,thten1
    real, intent(inout), dimension(ibm:iem,jbm:jem,kbm:kem,numq) :: qa,qten
    real, intent(inout), dimension(ibt:iet,jbt:jet,kbt:ket) :: tkea,tketen

    integer :: n,m,k,i,j,b,kk,ierr
    real :: rts,us,vs,ur,ut,tem,temw,tu,tv
    double precision :: n1,n2
#ifdef MPI
    integer :: reqs(nsp+nrp)
#endif

    ! sample the azimuthal average when the step crosses a sample time
    ! (and at the first step of a new run)
    n1 = floor( mtime/sdt + 1.0d-6 )
    n2 = floor( (mtime+dble(dt))/sdt + 1.0d-6 )
    if( n2.gt.n1 .or. nsamp.eq.0 )   &
      call azav_sample(xh,yh,ua,va,wa,tha,qa,tkea)

    IF( mtime.lt.dble(recycle_spinup) )THEN
      call ring_noise(mtime,(/.true.,.true.,.true.,.true./),recycle_prt_mag,100,  &
                      xh,xf,yh,yf,zh,zf,ua,va,wa,tha)
      return
    ENDIF

    if( adapt_dt.eq.1 )then
      rts = 1.0/(recycle_tscale_fac*sngl(adtlast))
    else
      rts = 1.0/(recycle_tscale_fac*dt)
    endif

    !------------------------------------------------
    ! perturbations at the capture points
    do n=1,ncap
      i = ci(n)
      j = cj(n)
      b = cb(n)
      do k=1,krc
        kk = (k-1)*nv
        us = 0.5*(ua(i,j,k)+ua(i+1,j,k)) + umove
        vs = 0.5*(va(i,j,k)+va(i,j+1,k)) + vmove
        sbuf(kk+vur,n) =  us*ccos(n)+vs*csin(n) - amean(vur,b,k)
        sbuf(kk+vut,n) = -us*csin(n)+vs*ccos(n) - amean(vut,b,k)
        sbuf(kk+vw ,n) = wa(i,j,k)  - amean(vw ,b,k)
        sbuf(kk+vth,n) = tha(i,j,k) - amean(vth,b,k)
        if( vqv.gt.0 ) sbuf(kk+vqv,n) = qa(i,j,k,nqv) - amean(vqv,b,k)
        if( vtk.gt.0 ) sbuf(kk+vtk,n) = tkea(i,j,k)   - amean(vtk,b,k)
      enddo
    enddo

    !------------------------------------------------
    ! send them to the injection points
#ifdef MPI
    m = 0
    do n=1,nrp
      m = m+1
      call MPI_IRECV(rbuf(1,roff(n)+1),nv*krc*(roff(n+1)-roff(n)),MPI_REAL,   &
                     rsrc(n),8064,MPI_COMM_WORLD,reqs(m),ierr)
    enddo
    do n=1,nsp
      m = m+1
      call MPI_ISEND(sbuf(1,soff(n)+1),nv*krc*(soff(n+1)-soff(n)),MPI_REAL,   &
                     sdest(n),8064,MPI_COMM_WORLD,reqs(m),ierr)
    enddo
    call MPI_WAITALL(m,reqs,MPI_STATUSES_IGNORE,ierr)
#else
    rbuf(:,1:ninj) = sbuf(:,1:ncap)
#endif

    !------------------------------------------------
    ! relax the injection points toward mean + perturbation
    ! (u and v at the west and south faces of the injection cell, with the
    !  cell's azimuth)
    do n=1,ninj
      i = ii_(n)
      j = ij_(n)
      b = ib_(n)
      do k=1,krc
        kk = (k-1)*nv
        tem  = rts*taper(zh(1,1,k))
        ur = amean(vur,b,k) + rbuf(kk+vur,n)
        ut = amean(vut,b,k) + rbuf(kk+vut,n)
        tu = ur*icos(n) - ut*isin(n)
        tv = ur*isin(n) + ut*icos(n)
        if( im_(n).ne.3 ) uten1(i,j,k) = uten1(i,j,k) - tem*( (ua(i,j,k)+umove) - tu )
        if( im_(n).ne.2 ) vten1(i,j,k) = vten1(i,j,k) - tem*( (va(i,j,k)+vmove) - tv )
        if( im_(n).eq.1 )then
          thten1(i,j,k) = thten1(i,j,k) - tem*( tha(i,j,k) - (amean(vth,b,k)+rbuf(kk+vth,n)) )
          if( vqv.gt.0 )   &
            qten(i,j,k,nqv) = qten(i,j,k,nqv) - tem*( qa(i,j,k,nqv) - (amean(vqv,b,k)+rbuf(kk+vqv,n)) )
          if( k.ge.2 )then
            ! w and tke:  w levels (k = 1 is the surface)
            temw = rts*taper(zf(1,1,k))
            wten1(i,j,k) = wten1(i,j,k) - temw*( wa(i,j,k) - (amean(vw,b,k)+rbuf(kk+vw,n)) )
            if( vtk.gt.0 )   &
              tketen(i,j,k) = tketen(i,j,k) - temw*( tkea(i,j,k) - (amean(vtk,b,k)+rbuf(kk+vtk,n)) )
          endif
        endif
      enddo
    enddo

    end subroutine tor_recy_step

!-----------------------------------------------------------------------
!  restart file for the averaging history (processor 0)

    subroutine tor_recy_write(nrst)
    use input, only : myid
    implicit none
    integer, intent(in) :: nrst
    character(len=64) :: fname
    integer :: ios

    if( myid.ne.0 ) return
    fname = 'cm1rst_XXXXXX_tazav.dat'
    write(fname(8:13),'(i6.6)') nrst
    open(unit=51,file=trim(fname),form='unformatted',access='stream',status='replace',iostat=ios)
    if( ios.ne.0 )then
      print *,'  8065: error opening ',trim(fname)
      call stopcm1
    endif
    write(51) 20260001,nv,nb,krc,hl,nsamp
    write(51) hist
    close(unit=51)
    print *,'  wrote ',trim(fname)

    end subroutine tor_recy_write

    subroutine read_tazav(n)
    implicit none
    integer, intent(in) :: n
    character(len=64) :: fname
    integer :: ios,magic,nv2,nb2,krc2,hl2

    fname = 'cm1rst_XXXXXX_tazav.dat'
    write(fname(8:13),'(i6.6)') n
    open(unit=51,file=trim(fname),form='unformatted',access='stream',status='old',iostat=ios)
    if( ios.ne.0 )then
      print *,'  8066: cannot open ',trim(fname),' (circular recycling restart) '
      call stopcm1
    endif
    read(51) magic,nv2,nb2,krc2,hl2,nsamp
    if( magic.ne.20260001 .or. nv2.ne.nv .or. nb2.ne.nb .or. krc2.ne.krc .or. hl2.ne.hl )then
      print *,'  8067: ',trim(fname),' does not match this run: '
      print *,'    file:  nv,nb,krc,hl = ',nv2,nb2,krc2,hl2
      print *,'    run:   nv,nb,krc,hl = ',nv,nb,krc,hl
      call stopcm1
    endif
    read(51) hist
    close(unit=51)
    print *,'  read ',trim(fname),',  samples = ',nsamp

    end subroutine read_tazav

!-----------------------------------------------------------------------

  end module tor_recycle_module
