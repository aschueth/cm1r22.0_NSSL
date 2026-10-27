
    program newcombine2
    use netcdf
    implicit none

  !  combine.F    A program that combines the tiled grads-format CM1 output
  !               into one output file (in either grads or netcdf format)
  !
  !               See "namelist.combine" file for settings, and the "compile"
  !               file for compiling the code.
  !
  !  Last modified: 9 September 2026
  !
  !  Designed and tested for cm1r22.0 output


    character(len=60) :: ctlname,fname,newname,fname3,fname4
    character(len=6) :: type
    character(len=1) :: c1,c2,cfoo
    character(len=4) :: vfoo
    integer :: n,n1,ni,nj,nx,ny,nz,nt,num2d,num3d,nodex,nodey,nc
    integer :: nstart,nend,ninc
    real :: lon,lon1,lon2,lat,lat1,lat2,lev,lev1,lev2,mtime

    real, dimension(:), allocatable :: xx,yy,zz
    real, dimension(:,:), allocatable :: dat1,dat2
    character(len=12), dimension(:), allocatable :: varname
    character(len=60), dimension(:), allocatable :: description
    character(len=12), dimension(:), allocatable :: units

    integer i,j,k,np,fnum,numprocs,nn,nnn,nimax,njmax,ppnode,nodes,is,js,nvars
    integer :: myi,myj,orec,fooi,fooj,ncid,npmax,iostat,nconfig,nmetadata,nrec
    integer, dimension(:), allocatable :: nmyi,nmyj,nni,nnj,irec,myi1,myi2,myj1,myj2,nlev
    logical :: doit

    integer :: count,rate,maxr
    real :: clock_rate,xtime,mytime,time_last
    integer :: count_last
    real :: time_misc,time_read,time_write,time_transfer
    real :: time_total
    logical :: output_netcdf,output_grads,output_compress
    integer :: time_index,varid
    integer :: timeformat,timestats,outunits
    logical :: terrain_flag,procfiles
    integer :: output_format,output_filetype,                                 &
              output_interp,                                                  &
              output_rain,output_sws,output_svs,output_sps,output_srs,        &
              output_sgs,output_sus,output_shs,output_coldpool,               &
              output_sfcflx,output_sfcparams,output_sfcdiags,                 &
              output_psfc,output_zs,output_zh,output_basestate,               &
              output_th,output_thpert,output_prs,output_prspert,              &
              output_pi,output_pipert,output_rho,output_rhopert,output_tke,   &
              output_km,output_kh,                                            &
              output_qv,output_qvpert,output_q,output_dbz,output_buoyancy,    &
              output_u,output_upert,output_uinterp,                           &
              output_v,output_vpert,output_vinterp,output_w,output_winterp,   &
              output_vort,output_vortinterp,output_pv,output_uh,output_pblten, &
              output_dissten,output_fallvel,output_nm,output_def,             &
              output_radten,output_cape,output_cin,output_lcl,output_lfc,     &
              output_pwat,output_lwp,                                         &
              output_thbudget,output_qvbudget,                                &
              output_ubudget,output_vbudget,output_wbudget,output_pdcomp,     &
              output_qdiags,output_sedtend
    real :: output_z_max

    namelist /combine/ ctlname,nstart,nend,ninc,output_netcdf,output_compress
      namelist /param0/ nx,ny,nz,ppnode,                                &
                        timeformat,timestats,terrain_flag,procfiles,    &
                        outunits
      namelist /param9/                                                       &
              output_format,output_filetype,output_z_max,                     &
              output_interp,                                                  &
              output_rain,output_sws,output_svs,output_sps,output_srs,        &
              output_sgs,output_sus,output_shs,output_coldpool,               &
              output_sfcflx,output_sfcparams,output_sfcdiags,                 &
              output_psfc,output_zs,output_zh,output_basestate,               &
              output_th,output_thpert,output_prs,output_prspert,              &
              output_pi,output_pipert,output_rho,output_rhopert,output_tke,   &
              output_km,output_kh,                                            &
              output_qv,output_qvpert,output_q,output_dbz,output_buoyancy,    &
              output_u,output_upert,output_uinterp,                           &
              output_v,output_vpert,output_vinterp,output_w,output_winterp,   &
              output_vort,output_vortinterp,output_pv,output_uh,output_pblten, &
              output_dissten,output_fallvel,output_qdiags,output_sedtend,output_nm,output_def, &
              output_radten,output_cape,output_cin,output_lcl,output_lfc,     &
              output_pwat,output_lwp,                                         &
              output_thbudget,output_qvbudget,                                &
              output_ubudget,output_vbudget,output_wbudget,output_pdcomp

!------

401 format(i6.6)
402 format(a1)
403 format(i2.2)

!------

    output_grads = .false.
    output_netcdf = .false.

    print *
    print *,'  reading namelist.combine ... '
    open(unit=20,file='namelist.combine',form='formatted',status='old',access='sequential',err=8888)
    read(20,nml=combine)
    close(unit=20)
    print *,'  ... done '

    print *
    print *,'  reading namelist.input ... '
    open(unit=20,file='namelist.input',form='formatted',status='old',access='sequential',err=8888)
    read(20,nml=param0)
    read(20,nml=param9)
    close(unit=20)
    print *,'  ... done '

    print *
    print *,'  From namelist.input: '
    print *,'    ppnode          =  ',ppnode
    print *,'    output_filetype =  ',output_filetype
    print *
    print *,'  From namelist.combine: '
    print *,'    ctlname          =  ',trim(ctlname)
    print *,'    nstart           =  ',nstart
    print *,'    nend             =  ',nend
    print *,'    ninc             =  ',ninc
    print *,'    output_netcdf    =  ',output_netcdf
    print *,'    output_compress  =  ',output_compress
    print *

!-----------------------------------------------------------------------
!  checks:

      if( output_filetype.lt.3 .or. output_filetype.gt.4 )then
        print *
        print *,'  output_filetype = ',output_filetype
        print *
        print *,'  For this version of combine.F, output_filetype must be 3 or 4 '
        print *
        print *,'   stopping program .... '
        print *
        stop 11111
      endif

!-----------------------------------------------------------------------

      ! This initializes timer
      time_last = 0.0
      clock_rate = 0.0
      call system_clock(count,rate,maxr)
      clock_rate = 1.0/rate
      xtime = mytime(count_last,time_last,clock_rate)

      time_misc      =  0.0
      time_read      =  0.0
      time_write     =  0.0
      time_transfer  =  0.0

!-----------------------------------------------------------------------

    fname = ctlname
    doit = .true.
    n = len_trim(ctlname)
    print *,'  ctlname = ',ctlname
    print *,'  n = ',n
    do while( doit )
      if( fname(n:n).eq."_" ) doit = .false.
      if( doit )then
        if( n.eq.1 )then
          print *,'  could not identify file type '
          stop 34341
        endif
        n = n-1
      endif
    enddo

    c1 = fname(n+1:n+1)
    if( c1.eq.'x' .or. c1.eq.'y' .or. c1.eq.'z' )then
      c2 = fname(n+2:n+2)
      if( c2.ne.'v' ) stop 33333
    else
      c2 = ' '
    endif

    print *,'  c1,c2 = ',c1,' ',c2

!------
!  260901: check for nconfig:

    nconfig = 0
    if( c2.eq.'v' )then
      cfoo = fname(n+4:n+4)
    else
      cfoo = fname(n+3:n+3)
    endif
    print *,'  cfoo = ',cfoo
    if( cfoo.eq.'0' .or.  &
        cfoo.eq.'1' .or.  &
        cfoo.eq.'2' .or.  &
        cfoo.eq.'3' .or.  &
        cfoo.eq.'4' .or.  &
        cfoo.eq.'5' .or.  &
        cfoo.eq.'6' .or.  &
        cfoo.eq.'7' .or.  &
        cfoo.eq.'8' .or.  &
        cfoo.eq.'9' )then
      if( c2.eq.'v' )then
        read(fname(n+4:n+5),403) nconfig
      else
        read(fname(n+3:n+4),403) nconfig
      endif
    endif
    print *,'  nconfig = ',nconfig

!------

    if( output_netcdf )then

      if( nconfig.le.1 )then
        if( c2.eq.'v' )then
          fname3 = 'cm1out_t00%y4_xv.nc'
        else
          fname3 = 'cm1out_t00%y4_x.nc'
        endif
      else
        if( c2.eq.'v' )then
          fname3 = 'cm1out_t00%y4_xv.YY.nc'
          n1 = 18
        else
          fname3 = 'cm1out_t00%y4_x.YY.nc'
          n1 = 17
        endif
        write(fname3(n1:n1+1),403) nconfig
      endif
      write(fname3(15:15),402) c1

    else

      if( nconfig.le.1 )then
        if( c2.eq.'v' )then
          fname3 = 'cm1out_t00%y4_xv.dat'
        else
          fname3 = 'cm1out_t00%y4_xv.dat'
        endif
      else
        if( c2.eq.'v' )then
          fname3 = 'cm1out_t00%y4_xv.YY.dat'
          n1 = 18
        else
          fname3 = 'cm1out_t00%y4_x.YY.dat'
          n1 = 17
        endif
        write(fname3(n1:n1+1),403) nconfig
      endif
      write(fname3(15:15),402) c1

      output_grads = .true.

    endif

    if( nconfig.le.1 )then
      fname4 = 'cm1out_metadata.ctl'
    else
      fname4 = 'cm1out_metadata.XX.ctl'
      write(fname4(17:18),403) nconfig
    endif

!------

    print *
    print *,' nstart,nend,ninc=',nstart,nend,ninc
    print *,' ppnode = ',ppnode
    print *,' fname  = ',fname
    print *,' fname3 = ',fname3
    print *,' fname4 = ',fname4
    print *
    print *,' output_grads  = ',output_grads
    print *,' output_netcdf = ',output_netcdf
    print *
    print *,'  Processing ...'
    print *

    open(unit=20,file=fname,status='old')

    read(20,*)

    read(20,*)

    read(20,*)

    read(20,*)

    read(20,104) nx,type
104 format(5x,i6,1x,a6)
!!!    print *,'  nx,type = ',nx,type
    allocate( xx(nx) )
    xx = 0.0
    if(type.eq.'linear')then
      backspace(20)
      read(20,204) lon1,lon2
204   format(19x,es14.6e2,1x,es14.6e2)
!!!      print *,'  nx,lon1,lon2 = ',nx,lon1,lon2
      do i=1,nx
        xx(i) = lon1 + (i-1)*lon2
      enddo
    elseif(type.eq.'levels')then
      do n=1,nx
        read(20,217) lon
217     format(2x,es14.6e2)
        xx(n) = lon
      enddo
    else
      print *,'  unknown type'
      stop 11111
    endif

    read(20,105) ny,type
105 format(5x,i6,1x,a6)
    allocate( yy(ny) )
    yy = 0.0
    if(type.eq.'linear')then
      backspace(20)
      read(20,205) lat1,lat2
205   format(19x,es14.6e2,1x,es14.6e2)
!!!      print *,'  ny,lat1,lat2 = ',ny,lat1,lat2
      do j=1,ny
        yy(j) = lat1 + (j-1)*lat2
      enddo
    elseif(type.eq.'levels')then
      do n=1,ny
        read(20,217) lat
        yy(n) = lat
      enddo
    else
      print *,'  unknown type'
      stop 11111
    endif

    read(20,106) nz,type
106 format(5x,i6,1x,a6)
    allocate( zz(nz) )
    zz = 0.0
    if(type.eq.'linear')then
      backspace(20)
      read(20,206) lev1,lev2
206   format(19x,es14.6e2,1x,es14.6e2)
      do k=1,nz
        zz(k) = lev1 + (k-1)*lev2
      enddo
    elseif(type.eq.'levels')then
      do n=1,nz
        read(20,217) lev
        zz(n) = lev
      enddo
    else
      print *,'  unknown type'
      stop 11111
    endif

    read(20,107) nt
107 format(5x,i10)

    read(20,108) nvars
108 format(5x,i6)

    num2d = 0
    num3d = 0

    allocate( varname(nvars) )
    allocate( nlev(nvars) )
    allocate( description(nvars) )
    allocate( units(nvars) )

    DO n=1,nvars

      read(20,219) varname(n),nlev(n),description(n),units(n)
219   format(a12,1x,i6,4x,a60,1x,a12)

      if(nlev(n).eq.0)then
        num2d = num2d + 1
      else
        num3d = num3d + 1
      endif

    ENDDO

    close(unit=20)

!-----------------------------------------------------------------------

    open(unit=21,file='proc.info',status='old')

    doit = .true.

    do while( doit )

      read(21,301) type
301   format(a6)

      if( type.eq.'   nod' ) doit = .false.

    enddo

    backspace(21)
    read(21,302) nodex,nodey
302 format(17x,i12,i12)
    print *,'  nodex,nodey = ',nodex,nodey

    read(21,*)
    read(21,*)
    read(21,*)

    numprocs = nodex*nodey
    ppnode = min( ppnode , nodex*nodey )
    nodes = nodex*nodey/ppnode

    allocate( nmyi(0:numprocs-1) )
    nmyi = 0
    allocate( nmyj(0:numprocs-1) )
    nmyj = 0
    allocate( nni(0:numprocs-1) )
    nni = 0
    allocate( nnj(0:numprocs-1) )
    nnj = 0

    nimax = 0
    njmax = 0

!!!    print *
    do n=0,nodex*nodey-1
      read(21,*) nn,nmyi(n),nmyj(n),nni(n),nnj(n)
!!!      print *,n,nmyi(n),nmyj(n),nni(n),nnj(n)
      nimax = max( nimax , nni(n) )
      njmax = max( njmax , nnj(n) )
    enddo

    is = 0
    js = 0

    if( c1.eq.'u' .or. c1.eq.'z' .or. c1.eq.'y' )then
      nimax = nimax+1
      is = 1
    endif
    if( c1.eq.'v' .or. c1.eq.'z' .or. c1.eq.'x' )then
      njmax = njmax+1
      js = 1
    endif

    print *
    print *,'  is,js = ',is,js
    print *

    read(21,*)
    read(21,*)

    allocate( myi1(0:numprocs-1) )
    myi1 = 0
    allocate( myi2(0:numprocs-1) )
    myi2 = 0
    allocate( myj1(0:numprocs-1) )
    myj1 = 0
    allocate( myj2(0:numprocs-1) )
    myj2 = 0

!!!    print *
    do n=0,nodex*nodey-1
      read(21,*) nn,myi1(n),myi2(n),myj1(n),myj2(n)
!!!      print *,n,myi1(n),myi2(n),myj1(n),myj2(n)
    enddo
!!!    print *

    close(unit=21)

!-----------------------------------------------------------------------

    if( output_filetype.eq.3 ) ppnode = 1

    nodes = nodex * nodey / ppnode

    print *
    print *,'  num2d,num3d = ',num2d,num3d
    print *,'  nimax,njmax = ',nimax,njmax
    print *,'  nx,ny       = ',nx,ny
    print *,'  ppnode      = ',ppnode
    print *,'  nodes       = ',nodes
    print *

    allocate( dat1(nimax,njmax) )
    dat1 = 0.0
    allocate( dat2(nx,ny) )
    dat2 = 0.0
    allocate( irec(0:nodes-1) )
    irec = 0

!-----------------------------------------------------------------------

    open(unit=71,file=fname4,status='old')
    doit = .true.
    do while( doit )
      read(71,*) vfoo
      if( vfoo .eq. 'vars' ) doit = .false.
    enddo
    backspace(71)
    read(71,171) nmetadata
171 format(5x,i6)
    close(unit=71)

    print *
    print *,'  nmetadata = ',nmetadata

    print *,'  fname4 = ',fname4
    n = len_trim(fname4)
    write(fname4(n-2:n),172) 'dat'
172 format(a3)
    print *,'  fname4 = ',fname4
    print *

    open(unit=72,file=fname4,form='unformatted',access='direct',recl=4,status='old')

!-----------------------------------------------------------------------

    time_misc = time_misc +  mytime(count_last,time_last,clock_rate)

    DO nt=nstart,nend,ninc

      nrec = 1+(nt-1)*nmetadata
      read(72,rec=nrec) mtime

      print *
      print *
      print *,'  -------------------------------------------- '
      print *
      print *,'  nt,mtime = ',nt,mtime

      if( output_grads )then
        if( nconfig.le.1 )then
          if( c2.eq.'v' )then
            newname='cm1out_tXXXXXX_xv.dat'
          else
            newname='cm1out_tXXXXXX_x.dat'
          endif
        else
          if( c2.eq.'v' )then
            newname='cm1out_tXXXXXX_xv.YY.dat'
            n1 = 19
          else
            newname='cm1out_tXXXXXX_x.YY.dat'
            n1 = 18
          endif
          write(newname(n1:n1+1),403) nconfig
        endif
      elseif( output_netcdf )then
        if( nconfig.le.1 )then
          if( c2.eq.'v' )then
            newname='cm1out_tXXXXXX_xv.nc'
          else
            newname='cm1out_tXXXXXX_x.nc'
          endif
        else
          if( c2.eq.'v' )then
            newname='cm1out_tXXXXXX_xv.YY.nc'
            n1 = 19
          else
            newname='cm1out_tXXXXXX_x.YY.nc'
            n1 = 18
          endif
          write(newname(n1:n1+1),403) nconfig
        endif
      endif
      write(newname(9:14),401) nt
      write(newname(16:16),402) c1

      if( output_grads )then
        open(unit=57,file=newname,                 &
             form='unformatted',access='direct',   &
             recl=4*nx*ny,status='unknown')
        orec = 1
      elseif( output_netcdf )then
        print *
        print *,'  opening netcdf file ... '
        print *
        call     netcdf_prelim(newname,nx,ny,nz,xx,yy,zz,c1,nvars,nlev,varname,description,units,ncid,output_compress,mtime)
      endif

      if(output_filetype.eq.3)then
        npmax = nodex*nodey-1
      elseif(output_filetype.eq.4)then
        npmax = nodes-1
      endif

      print *,'  npmax,ppnode = ',npmax,ppnode

    if( output_filetype.eq.3 )then

      DO np=0,npmax
        fnum = 100+np
        if( nconfig.le.1 )then
          if( c2.eq.'v' )then
            fname="cm1out_pXXXXXX_tYYYYYY_xv.dat"
          else
            fname="cm1out_pXXXXXX_tYYYYYY_x.dat"
          endif
        else
          if( c2.eq.'v' )then
            fname="cm1out_pXXXXXX_tYYYYYY_xv.ZZ.dat"
            n1 = 27
          else
            fname="cm1out_pXXXXXX_tYYYYYY_x.ZZ.dat"
            n1 = 26
          endif
          write(fname(n1:n1+1),403) nconfig
        endif
        write(fname( 9:14),401) np
        write(fname(17:22),401) nt
        write(fname(24:24),402) c1
        print *,'  fname=',n,' ',fname
!!!        print *,'  n,fnum,fname=',n,fnum,' ',fname
!!!        print *,'    nni,nnj = ',nni(np),nnj(np)
        open(unit=fnum,file=fname,                 &
             form='unformatted',access='direct',   &
             recl=4*(nni(np)+is)*(nnj(np)+js),status='old')
        irec(np) = 1
      ENDDO

    elseif( output_filetype.eq.4 )then

      print *,'  nodes,ppnode = ',nodes,ppnode
      print *,'  nimax,njmax = ',nimax,njmax
      print *

      DO np=0,nodes-1
        fnum = 100+np
        if( nconfig.le.1 )then
          if( c2.eq.'v' )then
            fname="cm1out_nXXXXXX_tYYYYYY_xv.dat"
          else
            fname="cm1out_nXXXXXX_tYYYYYY_x.dat"
          endif
        else
          if( c2.eq.'v' )then
            fname="cm1out_nXXXXXX_tYYYYYY_xv.YY.dat"
            n1 = 27
          else
            fname="cm1out_nXXXXXX_tYYYYYY_x.YY.dat"
            n1 = 26
          endif
          write(fname(n1:n1+1),403) nconfig
        endif
        write(fname( 9:14),401) np
        write(fname(17:22),401) nt
        write(fname(24:24),402) c1
        print *,'  n,fnum,fname=',n,fnum,' ',fname
!!!        print *,'    nni,nnj = ',nni(np),nnj(np)
        open(unit=fnum,file=fname,                 &
             form='unformatted',access='direct',   &
             recl=4*nimax*njmax,status='old')
        irec(np) = 1
      ENDDO

    else

      stop 74377

    endif

      nc = 0
      time_index = 1    ! kludge !

      time_misc = time_misc +  mytime(count_last,time_last,clock_rate)

      ! 2d fields:
      do n=1,num2d
        nc = nc+1
        print *,'  2d = ',n,nc
        call readit(nimax,njmax,nx,ny,dat1,dat2,ppnode,nodes,is,js,numprocs,irec,nni,nnj,myi1,myj1,  &
                    time_read,time_transfer,count_last,time_last,clock_rate,output_filetype,npmax)
        if( output_netcdf )then
          call disp_err( nf90_inq_varid(ncid,trim(varname(nc)),varid) )
          call disp_err( nf90_put_var(ncid,varid,dat2,(/1,1,time_index/),(/nx,ny,1/)) )
        elseif( output_grads )then
          write(57,rec=orec) ((dat2(i,j),i=1,nx),j=1,ny)
          orec = orec + 1
        endif
        time_write = time_write +  mytime(count_last,time_last,clock_rate)
      enddo

      ! 3d fields:
      do n=1,num3d
        nc = nc+1
        print *,'  3d = ',n,nc,nlev(nc)
        do k=1,nlev(nc)
!!!          print *,'    k = ',k
          call readit(nimax,njmax,nx,ny,dat1,dat2,ppnode,nodes,is,js,numprocs,irec,nni,nnj,myi1,myj1,  &
                      time_read,time_transfer,count_last,time_last,clock_rate,output_filetype,npmax)
          if( output_netcdf )then
            call disp_err( nf90_inq_varid(ncid,trim(varname(nc)),varid) )
            call disp_err( nf90_put_var(ncid,varid,dat2,(/1,1,k,time_index/),(/nx,ny,1,1/)) )
          elseif( output_grads )then
            write(57,rec=orec) ((dat2(i,j),i=1,nx),j=1,ny)
            orec = orec + 1
          endif
          time_write = time_write +  mytime(count_last,time_last,clock_rate)
        enddo
      enddo

      if( output_grads )then
        close(unit=57)
      elseif( output_netcdf )then
        call disp_err( nf90_close(ncid) )
      endif

      do np=0,nodes-1
        fnum = 100+np
        close(unit=fnum)
      enddo
      time_misc = time_misc +  mytime(count_last,time_last,clock_rate)

    ENDDO

!-----------------------------------------------------------------------

    time_total = time_misc+time_read+time_write+time_transfer

    print *
    print *,'                     time (s)          %   '
    print *
    print *,'  time_misc     = ',time_misc    ,time_misc/time_total
    print *,'  time_read     = ',time_read    ,time_read/time_total
    print *,'  time_write    = ',time_write   ,time_write/time_total
    print *,'  time_transfer = ',time_transfer,time_transfer/time_total
    print *
    print *,'  Total      = ',time_total
    print *

!-----------------------------------------------------------------------

    stop 99999

8888  print *
      print *,'  8888: error opening or reading namelist '
      print *,'    ... stopping program ... '
      print *

    end program newcombine2


!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


    subroutine readit(nimax,njmax,nx,ny,dat1,dat2,ppnode,nodes,is,js,numprocs,irec,nni,nnj,myi1,myj1,  &
                      time_read,time_transfer,count_last,time_last,clock_rate,output_filetype,npmax)
    implicit none

    integer, intent(in) :: nimax,njmax
    integer, intent(in) :: nx,ny
    real, intent(inout), dimension(nimax,njmax) :: dat1
    real, intent(inout), dimension(nx,ny) :: dat2
    integer, intent(in) :: ppnode,nodes,is,js,numprocs
    integer, intent(inout), dimension(0:nodes-1) :: irec
    integer, intent(in), dimension(0:numprocs-1) :: nni,nnj,myi1,myj1
    real, intent(inout) :: time_read,time_transfer
    real, intent(inout) :: clock_rate
    real, intent(inout) :: time_last
    integer, intent(inout) :: count_last
    integer, intent(in) :: output_filetype,npmax

    integer :: i,j,nn,nnn,np,fnum,fooi,fooj
    real :: mytime

    nnn = -1
    do np=0,npmax
      fnum = 100+np
      do nn=1,ppnode
        nnn = nnn+1
        if(output_filetype.eq.3)then
          read(fnum,rec=irec(np)) ((dat1(i,j),i=1,nni(nnn)+is),j=1,nnj(nnn)+js)
        elseif(output_filetype.eq.4)then
          read(fnum,rec=irec(np)) ((dat1(i,j),i=1,nimax),j=1,njmax)
        endif
        irec(np) = irec(np)+1
        time_read = time_read +  mytime(count_last,time_last,clock_rate)
        fooi = myi1(nnn)-1
        fooj = myj1(nnn)-1
        do j=1,nnj(nnn)+js
        do i=1,nni(nnn)+is
          dat2(fooi+i,fooj+j)=dat1(i,j)
        enddo
        enddo
        time_transfer = time_transfer +  mytime(count_last,time_last,clock_rate)
      enddo
    enddo

    end subroutine readit

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine netcdf_prelim(newname,nx,ny,nz,xx,yy,zz,c1,nvars,nlev,varname,description,units,ncid,output_compress,mtime)
      use netcdf
      implicit none

      character*60, intent(in) :: newname
      integer, intent(in) :: nx,ny,nz
      real, intent(in), dimension(nx) :: xx
      real, intent(in), dimension(ny) :: yy
      real, intent(in), dimension(nz) :: zz
      character(len=1), intent(in) :: c1
      integer, intent(in) :: nvars
      integer, intent(in), dimension(nvars) :: nlev
      character(len=12), intent(in), dimension(nvars) :: varname
      character(len=60), intent(in), dimension(nvars) :: description
      character(len=12), intent(in), dimension(nvars) :: units
      integer, intent(out) :: ncid
      logical, intent(in) :: output_compress
      real, intent(in) :: mtime

      character*80 :: var
      character(len=2) :: xvar,yvar,zvar

      integer :: status,varid,ival,jval,kval,xid,yid,zid,timeid,n
      integer :: chkx,chky,time_index

      integer, parameter :: shuffle       = 1
      integer, parameter :: deflate       = 1
      integer, parameter :: deflate_level = 1

      print *,'  start netcdf_prelim '

      ival = nx
      jval = ny
      kval = nz

      chkx = nx
      chky = ny

      call disp_err( nf90_create( path=newname , cmode=IOR(nf90_netcdf4, nf90_classic_model) , ncid=ncid ) )

      if( c1.eq.'u' .or. c1.eq.'z' )then
        call disp_err( nf90_def_dim(ncid,'xf',chkx,xid) )
      else
        call disp_err( nf90_def_dim(ncid,'xh',chkx,xid) )
      endif
      if( c1.eq.'v' .or. c1.eq.'z' )then
        call disp_err( nf90_def_dim(ncid,'yf',chky,yid) )
      else
        call disp_err( nf90_def_dim(ncid,'yh',chky,yid) )
      endif
      if( c1.eq.'w' )then
        call disp_err( nf90_def_dim(ncid,'zf',kval,zid) )
      else
        call disp_err( nf90_def_dim(ncid,'zh',kval,zid) )
      endif
      call disp_err( nf90_def_dim(ncid,'time',nf90_unlimited,timeid) )

      call disp_err( nf90_def_var(ncid,"time",nf90_float,timeid,varid) )
      call disp_err( nf90_put_att(ncid,varid,"long_name","time since beginning of simulation") )
      call disp_err( nf90_put_att(ncid,varid,"units","seconds") )
      call disp_err( nf90_put_att(ncid,varid,"axis","T") )

      if( c1.eq.'u' .or. c1.eq.'z' )then
        xvar = "xf"
        call disp_err( nf90_def_var(ncid,xvar,nf90_float,xid,varid) )
        call disp_err( nf90_put_att(ncid,varid,"long_name","west-east location of staggered u grid points") )
        call disp_err( nf90_put_att(ncid,varid,"units","km") )
        call disp_err( nf90_put_att(ncid,varid,"axis","X") )
      else
        xvar = "xh"
        call disp_err( nf90_def_var(ncid,xvar,nf90_float,xid,varid) )
        call disp_err( nf90_put_att(ncid,varid,"long_name","west-east location of scalar grid points") )
        call disp_err( nf90_put_att(ncid,varid,"units","km") )
        call disp_err( nf90_put_att(ncid,varid,"axis","X") )
      endif

      if( c1.eq.'v' .or. c1.eq.'z' )then
        yvar = "yf"
        call disp_err( nf90_def_var(ncid,yvar,nf90_float,yid,varid) )
        call disp_err( nf90_put_att(ncid,varid,"long_name","south-north location of staggered v grid points") )
        call disp_err( nf90_put_att(ncid,varid,"units","km") )
        call disp_err( nf90_put_att(ncid,varid,"axis","Y") )
      else
        yvar = "yh"
        call disp_err( nf90_def_var(ncid,yvar,nf90_float,yid,varid) )
        call disp_err( nf90_put_att(ncid,varid,"long_name","south-north location of scalar grid points") )
        call disp_err( nf90_put_att(ncid,varid,"units","km") )
        call disp_err( nf90_put_att(ncid,varid,"axis","Y") )
      endif

      if( c1.eq.'w' )then
        zvar = "zf"
        call disp_err( nf90_def_var(ncid,zvar,nf90_float,zid,varid) )
        call disp_err( nf90_put_att(ncid,varid,"long_name","nominal height of staggered w grid points") )
        call disp_err( nf90_put_att(ncid,varid,"units","km") )
        call disp_err( nf90_put_att(ncid,varid,"axis","Z") )
      else
        zvar = "zh"
        call disp_err( nf90_def_var(ncid,zvar,nf90_float,zid,varid) )
        call disp_err( nf90_put_att(ncid,varid,"long_name","nominal height of scalar grid points") )
        call disp_err( nf90_put_att(ncid,varid,"units","km") )
        call disp_err( nf90_put_att(ncid,varid,"axis","Z") )
      endif

      do n=1,nvars
        if( nlev(n).eq.0 )then 
          call disp_err( nf90_def_var(ncid,trim(varname(n)),nf90_float,(/xid,yid,timeid/),varid) )
        else
          call disp_err( nf90_def_var(ncid,trim(varname(n)),nf90_float,(/xid,yid,zid,timeid/),varid) )
        endif
        call disp_err( nf90_put_att(ncid,varid,"long_name",trim(description(n))) )
        call disp_err( nf90_put_att(ncid,varid,"units",trim(units(n))) )
        if( nlev(n).eq.0 )then 
          call disp_err( NF90_DEF_VAR_CHUNKING(ncid,varid,NF90_CHUNKED,(/chkx,chky,1/)) )
        else
          call disp_err( NF90_DEF_VAR_CHUNKING(ncid,varid,NF90_CHUNKED,(/chkx,chky,1,1/)) )
        endif
        if( output_compress )then
          call disp_err( nf90_def_var_deflate(ncid,varid,shuffle,deflate,deflate_level) )
        endif
      enddo

      call disp_err( nf90_put_att(ncid,nf90_global,"missing_value",-999999.9) )

      call disp_err( nf90_enddef(ncid) )

      call disp_err( nf90_inq_varid(ncid,xvar,varid) )
      call disp_err( nf90_put_var(ncid,varid,xx,(/1/),(/nx/)) )
      call disp_err( nf90_inq_varid(ncid,yvar,varid) )
      call disp_err( nf90_put_var(ncid,varid,yy,(/1/),(/ny/)) )
      call disp_err( nf90_inq_varid(ncid,zvar,varid) )
      call disp_err( nf90_put_var(ncid,varid,zz,(/1/),(/nz/)) )

      time_index = 1

      call disp_err( nf90_inq_varid(ncid,'time',varid) )
      call disp_err( nf90_put_var(ncid,varid,mtime,(/time_index/)) )

      print *,'  end netcdf_prelim '

      end subroutine netcdf_prelim

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine disp_err( status )
      use netcdf
      implicit none

      integer, intent(in) :: status

      logical, parameter :: stop_on_error = .true.

      IF( status.ne.nf90_noerr )THEN
        IF( stop_on_error )THEN
          print *,'  netcdf status returned an error: ', status,' ... stopping program'
          print *
          print *,nf90_strerror(status)
          print *
          stop 4444
        ENDIF
      ENDIF

      end subroutine disp_err

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      real function mytime(count_last,time_last,clock_rate)
      implicit none

      integer, intent(inout) :: count_last
      real, intent(inout) :: time_last
      real, intent(in) :: clock_rate

      integer count,rate,max
      real time_current,rcount

      !  Platform-independent timer

      call system_clock(count,rate,max)
      if( count.lt.count_last )then
        ! simple kludge ... do nothing
        ! fix some other day   (GHB, 101018)
!!!        rcount = float(count+max)
!!!        time_current=rcount*clock_rate
!!!        mytime=time_current-time_last
!!!        rcount = float(count)
!!!        time_current=rcount*clock_rate
        rcount = float(count)
        time_current=rcount*clock_rate
        mytime=0.0
      else
        rcount = float(count)
        time_current=rcount*clock_rate
        mytime=time_current-time_last
      endif
      time_last=time_current
      count_last=count

      end function mytime

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

