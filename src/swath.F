  MODULE swath_module

  !=====================================================================
  !  Ground-relative swaths of a moving domain (imove = 1).
  !
  !  The second copy (n = 2) of the swath fields (rain, raincv, hail,
  !  sws, svs, sps, srs, sgs, sus, shs) is fixed to the ground.  At the
  !  end of each time step it is shifted by whole cells when the domain
  !  has moved to the next cell (the nearest whole number of cells moved
  !  since t = 0, as for the surface fields, nest.F), so that values are
  !  copied exactly:  nothing is smeared, and each ground cell's value
  !  sits on exactly one grid point (rain adds up in the same order on any
  !  number of processors).  After nshx,nshy shifts, grid cell i (whole
  !  domain) holds ground cell i + nshx.
  !
  !  The row or column that leaves the domain goes to an archive on
  !  processor 0 (ground-fixed, grown as needed);  the row or column that
  !  enters takes the archive's values there (if the domain returns over
  !  ground it has already crossed), else the initial values.
  !
  !  The whole track (archive plus the current domain) is written to
  !  cm1out_swath.nc at each output time (rewritten each time), and the
  !  archive to cm1rst_swath_XXXXXX.dat with each restart file.
  !
  !  Uniform horizontal grids only;  with stretch_x or stretch_y >= 1
  !  the old advection of the swaths (movesfc) is used.
  !=====================================================================

  use input
#ifdef MPI
  use mpi
#endif
#ifdef NETCDF
  use netcdf
#endif

  implicit none

  private
  public :: swath_on, swath_rstnum, swath_init, swath_move, swath_write, swath_restart_write

  logical :: swath_on = .false.
  integer :: swath_rstnum = 0       ! > 0:  read the archive of this restart (restart_read)

  integer, parameter :: nfld = 10
  character(len=6), dimension(nfld), parameter :: fname = (/                       &
        'rain  ','raincv','hail  ','sws   ','svs   ','sps   ','srs   ','sgs   ','sus   ','shs   ' /)
  character(len=48), dimension(nfld), parameter :: lname = (/                      &
        'accumulated surface rainfall                    ',                        &
        'accumulated surface rainfall (cumulus)          ',                        &
        'accumulated surface hail                        ',                        &
        'max windspeed at lowest level                   ',                        &
        'max vert vorticity at lowest level              ',                        &
        'min pressure at lowest level                    ',                        &
        'max surface rainwater                           ',                        &
        'max surface graupel/hail                        ',                        &
        'max w at 5 km AGL                               ',                        &
        'max integrated updraft helicity                 ' /)
  character(len=8), dimension(nfld), parameter :: units = (/                       &
        'cm      ','cm      ','cm      ','m/s     ','s^(-1)  ','Pa      ','kg/kg   ',  &
        'kg/kg   ','m/s     ','m2/s2   ' /)
  ! initial values (init3d.F)
  real, dimension(nfld), parameter :: ival = (/ 0.0, 0.0, 0.0, 0.0, -1000.0, 200000.0,  &
                                                0.0, 0.0, -1000.0, 0.0 /)

  integer :: nshx = 0, nshy = 0
  double precision :: xorg = 0.0d0, yorg = 0.0d0   ! x,y of whole-domain cell 1 at t = 0 (m)

  ! archive (processor 0):  ground cells ax1:ax2, ay1:ay2 (allocated),
  ! ux1:ux2, uy1:uy2 (stored so far)
  integer :: ax1 = 1, ax2 = 0, ay1 = 1, ay2 = 0
  integer :: ux1 = 1, ux2 = 0, uy1 = 1, uy2 = 0
  real, allocatable, dimension(:,:,:) :: arc

  CONTAINS

!-----------------------------------------------------------------------
!  Before the time loop (after a restart has been read):  the shifts done
!  so far, and the archive of a restart

      subroutine swath_init(dlx,dly,xh,yh)
      double precision, intent(in) :: dlx,dly
      real, intent(in), dimension(ib:ie) :: xh
      real, intent(in), dimension(jb:je) :: yh

      character(len=40) :: fn
      logical :: there
      integer :: n1,n2,n3,n4,nf

      swath_on = ( imove.eq.1 .and. stretch_x.eq.0 .and. stretch_y.eq.0 )
      if( .not. swath_on ) return

      nshx = nint( dlx/dble(dx) )
      nshy = nint( dly/dble(dy) )
      xorg = dble(xh(1)) - dble(myi1-1)*dble(dx)
      yorg = dble(yh(1)) - dble(myj1-1)*dble(dy)

      if( myid.ne.0 ) return
      print *
      print *,'  swaths:  ground-relative copies follow the ground by whole-cell shifts '
      print *,'           (shifts so far:  ',nshx,nshy,')'
      if( swath_rstnum.gt.0 )then
        fn = 'cm1rst_swath_XXXXXX.dat'
        write(fn(14:19),'(i6.6)') swath_rstnum
        inquire(file=fn,exist=there)
        if( there )then
          open(unit=54,file=fn,form='unformatted',access='stream',status='old')
          read(54) nf,n1,n2,n3,n4
          if( nf.ne.nfld )then
            print *,'  swath_init:  ',trim(fn),' has ',nf,' fields (expected ',nfld,')'
            call stopcm1
          endif
          ax1 = n1
          ax2 = n2
          ay1 = n3
          ay2 = n4
          if( allocated(arc) ) deallocate(arc)
          allocate( arc(ax1:ax2,ay1:ay2,nfld) )
          if( ax2.ge.ax1 .and. ay2.ge.ay1 ) read(54) arc
          close(unit=54)
          ux1 = ax1
          ux2 = ax2
          uy1 = ay1
          uy2 = ay2
          print *,'           archive from ',trim(fn),':  ground cells ',ax1,ax2,ay1,ay2
        else
          print *,'           (no ',trim(fn),':  the track before the restart is not kept)'
        endif
      endif
      print *

      end subroutine swath_init

!-----------------------------------------------------------------------
!  End of a time step:  shift the ground-relative copies (n = 2) by whole
!  cells to the domain's new position.  Collective.

      subroutine swath_move(dlx,dly,rain,raincv,hail,sws,svs,sps,srs,sgs,sus,shs)
      use nest_module, only : shift2
      double precision, intent(in) :: dlx,dly
      real, intent(inout), dimension(ib:ie,jb:je,nrain) :: rain,raincv,hail,sws,svs,sps,srs,sgs,sus,shs

      integer :: tx,ty,sx,sy,len,i,j,n,g,ierr
      real, allocatable, dimension(:,:) :: sb,rb

      if( .not. swath_on ) return
      tx = nint( dlx/dble(dx) )
      ty = nint( dly/dble(dy) )
      if( tx.eq.nshx .and. ty.eq.nshy ) return

      allocate( sb(max(nx,ny),nfld), rb(max(nx,ny),nfld) )

      do while( tx.ne.nshx .or. ty.ne.nshy )
        sx = 0
        sy = 0
        if( tx.ne.nshx )then
          sx = sign(1,tx-nshx)
        else
          sy = sign(1,ty-nshy)
        endif

        !--- the leaving column/row (whole-domain index) to the archive
        sb = 0.0
        if( sx.ne.0 )then
          len = ny
          g = 1
          if( sx.eq.-1 ) g = nx
          if( g.ge.myi1 .and. g.le.myi2 )then
            i = g-myi1+1
            do j=1,nj
              call getf(i,j,sb(myj1+j-1,:))
            enddo
          endif
        else
          len = nx
          g = 1
          if( sy.eq.-1 ) g = ny
          if( g.ge.myj1 .and. g.le.myj2 )then
            j = g-myj1+1
            do i=1,ni
              call getf(i,j,sb(myi1+i-1,:))
            enddo
          endif
        endif
#ifdef MPI
        ! (one processor holds each point:  the sum of zeros is exact)
        call MPI_REDUCE(sb,rb,size(sb),MPI_REAL,MPI_SUM,0,MPI_COMM_WORLD,ierr)
#else
        rb = sb
#endif
        if( myid.eq.0 )then
          if( sx.ne.0 )then
            call arc_store(g+nshx,g+nshx,1+nshy,ny+nshy,rb(1:len,:))
          else
            call arc_store(1+nshx,nx+nshx,g+nshy,g+nshy,rb(1:len,:))
          endif
        endif

        !--- shift
        call shift_all(sx,sy)
        nshx = nshx+sx
        nshy = nshy+sy

        !--- the entering column/row from the archive (or initial values)
        if( myid.eq.0 )then
          if( sx.ne.0 )then
            g = nx
            if( sx.eq.-1 ) g = 1
            call arc_fetch(g+nshx,g+nshx,1+nshy,ny+nshy,rb(1:len,:))
          else
            g = ny
            if( sy.eq.-1 ) g = 1
            call arc_fetch(1+nshx,nx+nshx,g+nshy,g+nshy,rb(1:len,:))
          endif
        endif
#ifdef MPI
        call MPI_BCAST(rb,size(rb),MPI_REAL,0,MPI_COMM_WORLD,ierr)
#endif
        if( sx.ne.0 )then
          g = nx
          if( sx.eq.-1 ) g = 1
          if( g.ge.myi1 .and. g.le.myi2 )then
            i = g-myi1+1
            do j=1,nj
              call setf(i,j,rb(myj1+j-1,:))
            enddo
          endif
        else
          g = ny
          if( sy.eq.-1 ) g = 1
          if( g.ge.myj1 .and. g.le.myj2 )then
            j = g-myj1+1
            do i=1,ni
              call setf(i,j,rb(myi1+i-1,:))
            enddo
          endif
        endif
      enddo

      deallocate( sb, rb )

      contains

        subroutine getf(i,j,v)
        integer, intent(in) :: i,j
        real, intent(out), dimension(nfld) :: v
        v(1) = rain(i,j,2)
        v(2) = raincv(i,j,2)
        v(3) = hail(i,j,2)
        v(4) = sws(i,j,2)
        v(5) = svs(i,j,2)
        v(6) = sps(i,j,2)
        v(7) = srs(i,j,2)
        v(8) = sgs(i,j,2)
        v(9) = sus(i,j,2)
        v(10) = shs(i,j,2)
        end subroutine getf

        subroutine setf(i,j,v)
        integer, intent(in) :: i,j
        real, intent(in), dimension(nfld) :: v
        rain(i,j,2) = v(1)
        raincv(i,j,2) = v(2)
        hail(i,j,2) = v(3)
        sws(i,j,2) = v(4)
        svs(i,j,2) = v(5)
        sps(i,j,2) = v(6)
        srs(i,j,2) = v(7)
        sgs(i,j,2) = v(8)
        sus(i,j,2) = v(9)
        shs(i,j,2) = v(10)
        end subroutine setf

        subroutine shift_all(sx,sy)
        integer, intent(in) :: sx,sy
        call shift2(rain(ib,jb,2),sx,sy)
        call shift2(raincv(ib,jb,2),sx,sy)
        call shift2(hail(ib,jb,2),sx,sy)
        call shift2(sws(ib,jb,2),sx,sy)
        call shift2(svs(ib,jb,2),sx,sy)
        call shift2(sps(ib,jb,2),sx,sy)
        call shift2(srs(ib,jb,2),sx,sy)
        call shift2(sgs(ib,jb,2),sx,sy)
        call shift2(sus(ib,jb,2),sx,sy)
        call shift2(shs(ib,jb,2),sx,sy)
        end subroutine shift_all

      end subroutine swath_move

!-----------------------------------------------------------------------
!  Archive (processor 0):  store a row or column of ground cells
!  (i1:i2, j1:j2;  one of them a single cell), growing the archive

      subroutine arc_store(i1,i2,j1,j2,v)
      integer, intent(in) :: i1,i2,j1,j2
      real, intent(in), dimension(:,:) :: v
      integer :: i,j,m
      call arc_grow(i1,i2,j1,j2)
      if( ux2.ge.ux1 .and. uy2.ge.uy1 )then
        ux1 = min(ux1,i1)
        ux2 = max(ux2,i2)
        uy1 = min(uy1,j1)
        uy2 = max(uy2,j2)
      else
        ux1 = i1
        ux2 = i2
        uy1 = j1
        uy2 = j2
      endif
      m = 0
      do j=j1,j2
      do i=i1,i2
        m = m+1
        arc(i,j,:) = v(m,:)
      enddo
      enddo
      end subroutine arc_store

      subroutine arc_fetch(i1,i2,j1,j2,v)
      integer, intent(in) :: i1,i2,j1,j2
      real, intent(out), dimension(:,:) :: v
      integer :: i,j,m
      m = 0
      do j=j1,j2
      do i=i1,i2
        m = m+1
        if( i.ge.ax1 .and. i.le.ax2 .and. j.ge.ay1 .and. j.le.ay2 )then
          v(m,:) = arc(i,j,:)
        else
          v(m,:) = ival(:)
        endif
      enddo
      enddo
      end subroutine arc_fetch

      subroutine arc_grow(i1,i2,j1,j2)
      ! make the archive cover ground cells i1:i2, j1:j2 (new cells:
      ! initial values;  grown in steps of 64 cells)
      integer, intent(in) :: i1,i2,j1,j2
      integer :: n1,n2,n3,n4,n
      real, allocatable, dimension(:,:,:) :: t
      integer, parameter :: chunk = 64
      if( ax2.ge.ax1 .and. ay2.ge.ay1 )then
        if( i1.ge.ax1 .and. i2.le.ax2 .and. j1.ge.ay1 .and. j2.le.ay2 ) return
        n1 = ax1
        n2 = ax2
        n3 = ay1
        n4 = ay2
        if( i1.lt.ax1 ) n1 = min(i1,ax1-chunk)
        if( i2.gt.ax2 ) n2 = max(i2,ax2+chunk)
        if( j1.lt.ay1 ) n3 = min(j1,ay1-chunk)
        if( j2.gt.ay2 ) n4 = max(j2,ay2+chunk)
      else
        n1 = i1
        n2 = i2
        n3 = j1
        n4 = j2
      endif
      allocate( t(n1:n2,n3:n4,nfld) )
      do n=1,nfld
        t(:,:,n) = ival(n)
      enddo
      if( allocated(arc) )then
        if( ax2.ge.ax1 .and. ay2.ge.ay1 ) t(ax1:ax2,ay1:ay2,:) = arc(ax1:ax2,ay1:ay2,:)
        deallocate( arc )
      endif
      call move_alloc(t,arc)
      ax1 = n1
      ax2 = n2
      ay1 = n3
      ay2 = n4
      end subroutine arc_grow

!-----------------------------------------------------------------------
!  Restart:  the archive, to cm1rst_swath_XXXXXX.dat (processor 0)

      subroutine swath_restart_write(rstnum)
      integer, intent(in) :: rstnum
      character(len=40) :: fn
      if( .not. swath_on .or. myid.ne.0 ) return
      fn = 'cm1rst_swath_XXXXXX.dat'
      write(fn(14:19),'(i6.6)') rstnum
      open(unit=54,file=fn,form='unformatted',access='stream',status='replace')
      write(54) nfld,ux1,ux2,uy1,uy2
      if( ux2.ge.ux1 .and. uy2.ge.uy1 ) write(54) arc(ux1:ux2,uy1:uy2,:)
      close(unit=54)
      print *,'  swaths:  wrote ',trim(fn),'  (archive of ground cells ',ux1,ux2,uy1,uy2,')'
      end subroutine swath_restart_write

!-----------------------------------------------------------------------
!  Output:  the whole track (archive plus the current domain) on the
!  ground-fixed grid, to cm1out_swath.nc (rewritten each time).
!  Collective.

      subroutine swath_write(t,rain,raincv,hail,sws,svs,sps,srs,sgs,sus,shs)
      use ext_module, only : ext_latlon
      double precision, intent(in) :: t
      real, intent(in), dimension(ib:ie,jb:je,nrain) :: rain,raincv,hail,sws,svs,sps,srs,sgs,sus,shs

#ifdef NETCDF
      logical, dimension(nfld) :: on
      integer :: g1,g2,h1,h2,mx,my,i,j,n,ierr,ncid,xid,yid,vid,status
      integer, dimension(nfld) :: varid
      integer :: latid,lonid
      logical :: ll
      real, allocatable, dimension(:,:) :: sb,rb,out
      real, allocatable, dimension(:) :: xg,yg
      real(8) :: la,lo
      real, allocatable, dimension(:,:) :: lat,lon

      if( .not. swath_on ) return

      on = .false.
      on(1) = output_rain.eq.1 .and. imoist.eq.1
      on(2) = output_rain.eq.1 .and. imoist.eq.1 .and. cuparam.ge.1
      on(3) = output_hail.eq.1 .and. imoist.eq.1
      on(4) = output_sws.eq.1
      on(5) = output_svs.eq.1
      on(6) = output_sps.eq.1
      on(7) = output_srs.eq.1
      on(8) = output_sgs.eq.1
      on(9) = output_sus.eq.1
      on(10) = output_shs.eq.1
      if( .not. any(on) ) return

      ! the ground cells:  archive and current domain
      g1 = 1+nshx
      g2 = nx+nshx
      h1 = 1+nshy
      h2 = ny+nshy
      if( myid.eq.0 .and. ux2.ge.ux1 .and. uy2.ge.uy1 )then
        g1 = min(g1,ux1)
        g2 = max(g2,ux2)
        h1 = min(h1,uy1)
        h2 = max(h2,uy2)
      endif
      mx = g2-g1+1
      my = h2-h1+1

      allocate( sb(nx,ny), rb(nx,ny) )
      if( myid.eq.0 )then
        allocate( out(mx,my), xg(mx), yg(my) )
        do i=1,mx
          xg(i) = real( 0.001d0*( xorg + dble(g1+i-2)*dble(dx) ) )
        enddo
        do j=1,my
          yg(j) = real( 0.001d0*( yorg + dble(h1+j-2)*dble(dy) ) )
        enddo
        ! latitude, longitude (external data on a Lambert grid)
        ll = .false.
        if( ext_read.eq.1 )then
          allocate( lat(mx,my), lon(mx,my) )
          do j=1,my
          do i=1,mx
            call ext_latlon(1000.0d0*dble(xg(i)),1000.0d0*dble(yg(j)),la,lo,ll)
            lat(i,j) = real(la)
            lon(i,j) = real(lo)
          enddo
          enddo
        endif

        status = nf90_create('cm1out_swath.nc',IOR(nf90_netcdf4,nf90_classic_model),ncid)
        call chk(status,'create cm1out_swath.nc')
        call chk( nf90_def_dim(ncid,'xh',mx,xid) ,'dim')
        call chk( nf90_def_dim(ncid,'yh',my,yid) ,'dim')
        call chk( nf90_put_att(ncid,nf90_global,'title','CM1 ground-relative swaths of a moving domain') ,'att')
        call chk( nf90_put_att(ncid,nf90_global,'time',t) ,'att')
        call chk( nf90_put_att(ncid,nf90_global,'time_units','s') ,'att')
        call chk( nf90_put_att(ncid,nf90_global,'note',                                                 &
             'x,y fixed to the ground (the domain coordinates at t = 0); maxima/minima and totals since t = 0') ,'att')
        call chk( nf90_put_att(ncid,nf90_global,'domain_x1_x2_y1_y2',                                   &
             (/ real(0.001d0*(xorg+dble(nshx)*dble(dx))), real(0.001d0*(xorg+dble(nshx+nx-1)*dble(dx))), &
                real(0.001d0*(yorg+dble(nshy)*dble(dy))), real(0.001d0*(yorg+dble(nshy+ny-1)*dble(dy))) /) ) ,'att')
        call chk( nf90_def_var(ncid,'xh',nf90_float,(/xid/),vid) ,'def xh')
        call chk( nf90_put_att(ncid,vid,'long_name','x of cell centre (ground-relative)') ,'att')
        call chk( nf90_put_att(ncid,vid,'units','km') ,'att')
        call chk( nf90_def_var(ncid,'yh',nf90_float,(/yid/),vid) ,'def yh')
        call chk( nf90_put_att(ncid,vid,'long_name','y of cell centre (ground-relative)') ,'att')
        call chk( nf90_put_att(ncid,vid,'units','km') ,'att')
        if( ll )then
          call chk( nf90_def_var(ncid,'lat',nf90_float,(/xid,yid/),latid) ,'def lat')
          call chk( nf90_put_att(ncid,latid,'units','degrees_north') ,'att')
          call chk( nf90_def_var(ncid,'lon',nf90_float,(/xid,yid/),lonid) ,'def lon')
          call chk( nf90_put_att(ncid,lonid,'units','degrees_east') ,'att')
        endif
        do n=1,nfld
          if( .not. on(n) ) cycle
          call chk( nf90_def_var(ncid,trim(fname(n)),nf90_float,(/xid,yid/),varid(n)) ,'def '//fname(n))
          call chk( nf90_def_var_deflate(ncid,varid(n),1,1,1) ,'deflate')
          call chk( nf90_put_att(ncid,varid(n),'long_name',trim(lname(n))) ,'att')
          call chk( nf90_put_att(ncid,varid(n),'units',trim(units(n))) ,'att')
        enddo
        call chk( nf90_enddef(ncid) ,'enddef')
        call chk( nf90_inq_varid(ncid,'xh',vid) ,'xh')
        call chk( nf90_put_var(ncid,vid,xg) ,'put xh')
        call chk( nf90_inq_varid(ncid,'yh',vid) ,'yh')
        call chk( nf90_put_var(ncid,vid,yg) ,'put yh')
        if( ll )then
          call chk( nf90_put_var(ncid,latid,lat) ,'put lat')
          call chk( nf90_put_var(ncid,lonid,lon) ,'put lon')
        endif
      endif

      do n=1,nfld
        if( .not. on(n) ) cycle
        ! the current domain (whole domain on processor 0)
        sb = 0.0
        do j=1,nj
        do i=1,ni
          sb(myi1+i-1,myj1+j-1) = fval(n,i,j)
        enddo
        enddo
#ifdef MPI
        call MPI_REDUCE(sb,rb,nx*ny,MPI_REAL,MPI_SUM,0,MPI_COMM_WORLD,ierr)
#else
        rb = sb
#endif
        if( myid.eq.0 )then
          out = ival(n)
          if( ux2.ge.ux1 .and. uy2.ge.uy1 ) out(ux1-g1+1:ux2-g1+1,uy1-h1+1:uy2-h1+1) = arc(ux1:ux2,uy1:uy2,n)
          out(1+nshx-g1+1:nx+nshx-g1+1,1+nshy-h1+1:ny+nshy-h1+1) = rb
          call chk( nf90_put_var(ncid,varid(n),out) ,'put '//fname(n))
        endif
      enddo

      if( myid.eq.0 )then
        call chk( nf90_close(ncid) ,'close cm1out_swath.nc')
        print *,'  swaths:  wrote cm1out_swath.nc  (',mx,' x ',my,' ground cells)'
        deallocate( out, xg, yg )
        if( allocated(lat) ) deallocate( lat, lon )
      endif
      deallocate( sb, rb )

      contains

        real function fval(n,i,j)
        integer, intent(in) :: n,i,j
        select case(n)
        case(1)
          fval = rain(i,j,2)
        case(2)
          fval = raincv(i,j,2)
        case(3)
          fval = hail(i,j,2)
        case(4)
          fval = sws(i,j,2)
        case(5)
          fval = svs(i,j,2)
        case(6)
          fval = sps(i,j,2)
        case(7)
          fval = srs(i,j,2)
        case(8)
          fval = sgs(i,j,2)
        case(9)
          fval = sus(i,j,2)
        case default
          fval = shs(i,j,2)
        end select
        end function fval

        subroutine chk(st,what)
        integer, intent(in) :: st
        character(len=*), intent(in) :: what
        if( st.ne.nf90_noerr )then
          print *,'  swath_write:  ',trim(what),':  ',trim(nf90_strerror(st))
          call stopcm1
        endif
        end subroutine chk
#else
      if( swath_on .and. myid.eq.0 ) print *,'  swaths:  cm1out_swath.nc needs CM1 built with netcdf '
#endif

      end subroutine swath_write

  END MODULE swath_module
