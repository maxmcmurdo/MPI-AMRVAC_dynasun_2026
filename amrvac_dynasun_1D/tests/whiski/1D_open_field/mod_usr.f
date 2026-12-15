module mod_usr

  use mod_whiski
  use mod_global_parameters
  use mod_random

  implicit none

  double precision :: usr_grav, Hr
  double precision :: stefboltz,heatunit,B0,theta,SRadius,kx,ly,bQ0, Ttop,&
      rhohc, Heatscale, hc, dya
  double precision, save :: avgrho0 = 1.9d5, avgrho = 1.9d5, q
  double precision, allocatable :: pa(:),ra(:), ya(:)
  double precision, allocatable, dimension(:), save :: rdist, rho, p, vr
  integer, save :: fsize
  integer, parameter :: jmax = 10000000

  ! The pseudo-random number generator
  integer :: n = 12
  type(rng_t) :: rng
  integer, parameter :: i8 = selected_int_kind(18)
  integer(i8)        :: seed(16334132)

  integer, parameter :: st_maxmodes=1000
  !OU variance corresponding to decay time and energy input rate
  double precision,save :: st_OUvar
 
  !Number of modes
  integer, save :: st_nmodes

  double precision ,save, dimension(3,st_maxmodes) :: st_mode, st_aka, st_akb
  double precision,save, dimension(6*st_maxmodes) ::st_OUphases
  double precision,save, dimension(st_maxmodes) ::st_ampl


  logical,save :: st_useStir, st_computeDt

  logical,save :: reproducible=.false.,saveReproducible=.true.
  integer,save :: randomSaveUnit

  double precision,save :: st_decay = 0.05
  double precision,save :: st_energy = 2.d2
  double precision,save :: st_stirmin = 1.00
  double precision,save :: st_stirmax = 8.00
  double precision,save :: st_spectform = 0.0
  double precision,save :: st_solweight = 0.3
  double precision,save :: st_solweightnorm = 1.00
  integer,save :: st_freq = 10

contains

  subroutine usr_init()
    call set_coordinate_system("Cartesian_1.75D")

    unit_length        = 6.961d10                                     ! cm
    unit_temperature   = 1.d6                                         ! K
    unit_numberdensity = 1.d9                                         ! cm-3

    usr_set_parameters  => initglobaldata_usr
    usr_init_one_grid   => initonegrid_usr
    usr_source          => special_source
    usr_gravity         => gravity
    usr_init_vector_potential=>initvecpot_usr
    usr_set_B0          => specialset_B0
    usr_set_J0          => specialset_J0
    usr_special_bc      => specialbound_usr
    usr_aux_output      => specialvar_output
    usr_process_global  => usrprocess_global
    usr_add_aux_names   => specialvarnames_output 

    call whiski_activate()
  end subroutine usr_init

  subroutine initglobaldata_usr()
    integer :: j, stat, ixOmin1,ixOmax1
    heatunit=unit_pressure/unit_time !3.697693390805347E-003 erg*cm-3/s

    usr_grav=-2.74d4*unit_length/unit_velocity**2 ! solar gravity
    bQ0=1.d-4/heatunit ! background heating power density
    stefboltz = const_sigma/heatunit/unit_length*unit_temperature**4
    Hr = 1.55d7/unit_length ! 155 km 
    Heatscale = 5.d9
    ! a coronal height at 10 Mm
    hc=1.d9/unit_length
    ! the number density at the coronal height
    rhohc=6.2d8/unit_numberdensity

    dya = 6*hc/dble(jmax) ! cells size of high-resolution 1D solar atmosphere
    B0=Busr/unit_magneticfield ! magnetic field strength at the bottom
    SRadius=6.961d10/unit_length ! Solar radius
    ! hydrostatic vertical stratification of density, temperature, pressure
    call inithdstatic

    fsize=0
    open(unit=100, file='rho.xyz', status = 'old', action = 'read')
    do
        read(100,*,iostat=stat)
        if (stat /= 0) exit
        fsize=fsize+1
    end do
    close(unit=100)
    allocate(rdist(fsize))
    allocate(rho(fsize))
    allocate(p(fsize))
    allocate(vr(fsize))

    open(unit=100, file='rho.xyz', status = 'old', action = 'read')
    open(unit=200, file='p.xyz', status = 'old', action = 'read')
    open(unit=300, file='vr.xyz', status = 'old', action = 'read')
    
    do j=1,fsize
       read(100,*) rdist(j), rho(j)
       read(200,*) rdist(j), p(j)
       read(300,*) rdist(j), vr(j)
    end do
    close(unit=100)
    close(unit=200)
    close(unit=300)
 
    !call Stir_init(restart=.false.)

  end subroutine initglobaldata_usr

  subroutine inithdstatic
    use mod_solar_atmosphere
    use mod_global_parameters
    ! initialize the table in a vertical line through the global domain
    integer :: j,na,ibc
    double precision, allocatable :: Ta(:),gg(:)
    double precision :: rpho,Tpho,wtra,res,rhob,pb,htra,htrc,Ttr,Ttrc,Fc,invT,&
       kappa
    integer :: simple_temperature_curve

    simple_temperature_curve=2

    allocate(ya(jmax),Ta(jmax),gg(jmax),pa(jmax),ra(jmax))

    select case(simple_temperature_curve)
    case(0)
      rpho=2.d14/unit_numberdensity !number density at the bottom of height table
      Tpho=6.161d3/unit_temperature ! temperature of chromosphere
      Ttop=1.5d6/unit_temperature ! estimated temperature in the top
      htra=2.d8/unit_length ! height of initial transition region
      wtra=2.7d7/unit_length ! width of initial transition region 
      Ttr=1.6d5/unit_temperature ! lowest temperature of upper profile
      Fc=2.d5/heatunit/unit_length ! constant thermal conduction flux
      kappa=8.d-7*unit_temperature&
         **3.5d0/unit_length/unit_density/unit_velocity**3
      do j=1,jmax
         ya(j)=(dble(j)-0.5d0)*dya
         if(ya(j)>htra) then
           Ta(j)=(3.5d0*Fc/kappa*(ya(j)-htra)+Ttr**3.5d0)**(2.d0/7.d0)
         else
           Ta(j)=Tpho+0.5d0*(Ttop-Tpho)*(tanh((ya(j)-htra-&
              2.7d7/unit_length)/wtra)+1.d0)
         endif
         gg(j)=usr_grav*(SRadius/(SRadius+ya(j)))**2
      enddo
      !! solution of hydrostatic equation 
      ra(1)=rpho
      pa(1)=rpho*Tpho
      invT=gg(1)/Ta(1)
      invT=0.d0
      do j=2,jmax
         invT=invT+(gg(j)/Ta(j)+gg(j-1)/Ta(j-1))*0.5d0
         pa(j)=pa(1)*dexp(invT*dya)
         ra(j)=pa(j)/Ta(j)
      end do
    case(1)
      do j=1,jmax
         ! get height table
         ya(j)=(dble(j)-0.5d0)*dya
         ! get gravity table
         gg(j)=usr_grav*(SRadius/(SRadius+ya(j)))**2
      enddo
      ! get density and pressure table in hydrostatic state with a preset temperature table
      call get_atm_para(ya,ra,pa,gg,jmax,'AL-C7',hc,rhohc)
    case(2)
     rpho=2.d14/unit_numberdensity !number density at the bottom of height table
     Tpho=6.161d3/unit_temperature ! temperature of chromosphere
     htra=2.d8/unit_length ! height of initial transition region
     htrc=0.002! height of initial transition region
     Ttrc=(0.75d0*0.0058d0**4*(exp(-htrc/Hr)+0.71d0-0.133d0/(1.d0 + &
        0.15d0*exp(-htrc/Hr)**0.73d0)**17.4d0))**0.25d0
     Fc=2.d5/heatunit/unit_length ! constant thermal conduction flux
     kappa=8.d-7*unit_temperature&
        **3.5d0/unit_length/unit_density/unit_velocity**3
     Ttop=1.5d6/unit_temperature ! estimated temperature in the top
     Ttr=1.6d5/unit_temperature ! lowest temperature of upper profile
     wtra=2.7d7/unit_length ! width of initial transition region 
     do j=1,jmax
      ya(j)=(dble(j)-0.5d0)*dya
      if (ya(j) < htrc) then
        Ta(j) = (0.75d0*0.0058d0**4*(exp(-ya(j)/Hr)+0.71d0-0.133d0/(1.d0 + &
           0.15d0*exp(-ya(j)/Hr)**0.73d0)**17.4d0))**0.25d0
      else if (ya(j)>htra) then
               Ta(j)=(3.5d0*Fc/kappa*(ya(j)-htra)+Ttr**3.5d0)**(2.d0/7.d0)
           else
               Ta(j)=Ttrc+0.5d0*(Ttop-Ttrc)*(tanh((ya(j)-htra-&
                  2.7d7/unit_length)/wtra)+1.d0)
      endif
      gg(j)=usr_grav*(SRadius/(SRadius+ya(j)))**2
     enddo
     ra(1)=rpho
     pa(1)=rpho*Ta(1)
     invT=gg(1)/Ta(1)
     invT=0.d0
     do j=2,jmax
      invT=invT+(gg(j)/Ta(j)+gg(j-1)/Ta(j-1))*0.5d0
      pa(j)=pa(1)*dexp(invT*dya)
      ra(j)=pa(j)/Ta(j)
     end do

    end select

    deallocate(gg,Ta)

  end subroutine inithdstatic

  subroutine initonegrid_usr(ixImin1,ixImax1,ixOmin1,ixOmax1,w,x)
    use mod_global_parameters
    ! initialize one grid
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: x(ixImin1:ixImax1,1:ndim)
    double precision, intent(inout) :: w(ixImin1:ixImax1,1:nw)
    double precision, allocatable :: Ta(:),gg(:)
    double precision :: rpho,Tpho,wtra,res,rhob,pb,htra,htrc,Ttr,Ttrc,Fc,invT,&
       kappa,delta
    integer :: j,ibc
    double precision, parameter :: pi = 3.141592653589793d0

    double precision :: trans, Hsc, Tmp, rbg, xdist
    integer :: ix1, na, ind

    logical, save :: first = .true.

    if (mype==0 .and. first) then
      write(*,*)'Unit time (s): ',unit_time
      write(*,*)'Unit velocity (km/s):',unit_velocity*1.d-5
      write(*,*)'Unit heat: ',heatunit
      write(*,*)'Unit pressure: ',unit_pressure
      write(*,*)'Unit density: ',unit_density
      write(*,*)'Unit B field (G):',unit_magneticfield
      first = .false.
    endif

    !trans = 1.d0 + 6*hc    
    !Tmp = 1.5d0
    !rbg = 1.d2
    !Hsc = Tmp/(2.74d4*unit_length/unit_velocity**2)
     
    !{do ix^DB=ixOmin^DB,ixOmax^DB\}
    !  if (x(ix^D,1) .le. trans) then
    !    na = floor((x(ix^D,1) - xprobmin1)/dya + 0.5d0) 
    !    res = x(ix^D,1) - xprobmin1 - (dble(na) - 0.5d0)*dya
    !    w(ix^D,rho_) = ra(na)+(one-cos(dpi*res/dya))/two*(ra(na+1)-ra(na))
    !    w(ix^D,p_) = pa(na)+(one-cos(dpi*res/dya))/two*(pa(na+1)-pa(na)) 
    !  endif
    !{end do\}
   
    !where(x(ixO^S,1) >= trans)
    !  w(ixO^S,rho_) = minval(ra)*dlog(x(ixO^S,1) - trans + 1.d0 + 0.1)**(-2.5)/(dlog(1.1d0)**(-2.5))
    !  w(ixO^S,p_) = minval(pa)*dlog(x(ixO^S,1) - trans + 1.d0 + 0.1)**(-2.5)/(dlog(1.1d0)**(-2.5))
    !  w(ixO^S,mom(1)) = 0.1 * (x(ixO^S,1) - trans)
    !endwhere

    w(ixOmin1:ixOmax1,mom(:)) = zero
     
    !pre-tabulated data
    do ix1 = ixOmin1,ixOmax1
       xdist = x(ix1,1)
       call findindex(xdist, fsize, rdist, ind)
       w(ix1,rho_) = rho(ind)
       w(ix1,p_) = p(ind)*(2.d0/3.d0)
       w(ix1,mom(1)) = vr(ind)
    end do
 
    if(B0field) then
      w(ixOmin1:ixOmax1,mag(:))=zero
    else if(stagger_grid) then
      call b_from_vector_potential(ixGslo1,ixGshi1,ixImin1,ixImax1,ixOmin1,&
         ixOmax1,block%ws,x)
      call whiski_face_to_center(ixOmin1,ixOmax1,block)
      !w(ixO^S,mag(3))= 0.d0
    else
      w(ixOmin1:ixOmax1,mag(1))= B0*x(ixOmin1:ixOmax1,1)**(-2.0)
      w(ixOmin1:ixOmax1,mag(2))= 0.d0
      w(ixOmin1:ixOmax1,mag(3))= 0.d0
    endif
     
    ! wkplus/minus are kink and wAplus/minus are Alfven waves 
 
    delta = 3e9/unit_length

    do ix1 = ixOmin1,ixOmax1
      if (x(ix1,1) < 1 + delta) then 
        w(ix1,wkminus_) = 6.0d-2*0.4d0*(cos(pi*(x(ix1,&
           1)-1.0d0)/delta)+1.5d0)  
        !w(ix1,wAminus_) = 6.0d-2*0.4d0*(cos(pi*(x(ix1,1)-1.0d0)/delta)+1.5d0)  
      else
        w(ix1,wkminus_) = 6.0d-2*0.2d0 !> usually zero but now has energy everywhere initially
        !w(ix1,wAminus_) = 6.0d-2*0.2d0 !> usually zero but now has energy everywhere initially
      end if
    end do
    
    call whiski_to_conserved(ixImin1,ixImax1,ixOmin1,ixOmax1,w,x)

  end subroutine initonegrid_usr

  subroutine findindex(xdist, fsize, rdist, ind)
    integer, intent(in) :: fsize
    double precision, intent(in) :: xdist
    double precision, intent(in) :: rdist(fsize)
    integer, intent(out) :: ind
    
    integer :: i
    double precision :: least

    least = xprobmax1
    ind = 1
    
    do i = 1, fsize
       if (least .gt. abs(xdist - rdist(i))) then
         least = abs(xdist - rdist(i))
         ind = i
       endif
    end do

  end subroutine findindex 

  subroutine initvecpot_usr(ixImin1,ixImax1, ixCmin1,ixCmax1, xC, A, idir)
    ! initialize the vectorpotential on the edges
    ! used by b_from_vectorpotential()
    integer, intent(in)                :: ixImin1,ixImax1, ixCmin1,ixCmax1,&
       idir
    double precision, intent(in)       :: xC(ixImin1:ixImax1,1:ndim)
    double precision, intent(out)      :: A(ixImin1:ixImax1)

    !if (idir==3) then
    !  A(ixC^S) = -B0/dtan(xC(ixC^S,2))/xC(ixC^S,1)
    !else
    !  A(ixC^S) = 0.d0
    !end if

  end subroutine initvecpot_usr


  subroutine specialbound_usr(qt,ixImin1,ixImax1,ixOmin1,ixOmax1,iB,w,x)
    use mod_global_parameters
    ! special boundary types, user defined
    integer, intent(in) :: ixOmin1,ixOmax1, iB, ixImin1,ixImax1
    double precision, intent(in) :: qt, x(ixImin1:ixImax1,1:ndim)
    double precision, intent(inout) :: w(ixImin1:ixImax1,1:nw)
    
    double precision :: bQgrid(ixImin1:ixImax1), wave_ref_fraction !(ixImin1:ixImax1)
    
    double precision :: pth(ixImin1:ixImax1),Pin(ixImin1:ixImax1),&
       Tmp(ixImin1:ixImax1),h1,h2,h3,h4,Hh1,Hh2
    double precision :: Ti,Temp, xdist, ggrid(ixImin1:ixImax1),&
        gradvA_int(ixImin1:ixImax1), vA_int(ixImin1:ixImax1)
    
    integer:: ixIMmin1,ixIMmax1, ix1, idir
   
    integer, save :: ind1, ind2, iter = 1
 
    logical, save :: first = .true.

    select case(iB)
    
    case(1)

      ixIMmin1=ixOmax1+1;ixIMmax1=ixOmax1+4;

      w(ixOmax1,mag(1)) = w(ixOmax1+1,mag(1)) 
      w(ixOmin1,mag(1)) = w(ixOmax1+1,mag(1))

      w(ixOmax1,mom(1)) = w(ixOmax1+1,mom(1)) 
      w(ixOmin1,mom(1)) = w(ixOmax1+1,mom(1))

      w(ixOmin1,wkminus_) = 6.0d-2 !w(ixOmax1+1,wkminus_) ! Need wkminus in the ghost cells such that energy is calculated properly
      w(ixOmax1,wkminus_) = 6.0d-2 !w(ixOmax1+1,wkminus_)

      w(ixOmin1,wkplus_) = w(ixOmax1+1,wkplus_) !wk+ open BBC to allow outflow (equally could set to zero)
      w(ixOmax1,wkplus_) = w(ixOmax1+1,wkplus_)

      w(ixOmin1,wAminus_) = w(ixOmax1+1,wAminus_) !Need wAminus in the ghost cells such that energy is calculated properly
      w(ixOmax1,wAminus_) = w(ixOmax1+1,wAminus_)

      w(ixOmin1,wAplus_) = w(ixOmax1+1,wAplus_)
      w(ixOmax1,wAplus_) = w(ixOmax1+1,wAplus_)
       
      call whiski_get_pthermal(w,x,ixImin1,ixImax1,ixIMmin1,ixIMmax1,pth)

      !Tmp(ixOmax1^%1ixO^S) = pth(ixOmax1+1^%1ixO^S)/(w(ixOmax1+1^%1ixO^S,rho_))   ! isothermal Temp into ghost cells
      h1 = x(ixOmax1+1,1) - x(ixOmax1,1) ! grid spacing
      
      ! Pressure update with constant gravity. Uses HSE to extrapolate back into the ghost cells the correct pressure
      ! - sign might appear wrong way round but gravity is positive so swaps round +-
      Pin(ixOmax1) = pth(2+ixOmax1) - 2*h1*usr_grav*w(ixOmax1+1,rho_)

      w(ixOmax1,rho_) = w(ixOmax1+2,rho_) - 2*h1*usr_grav*w(ixOmax1+1,&
         rho_)**2.d0/pth(ixOmax1+1)

      Tmp(ixOmax1) = Pin(ixOmax1)/(w(ixOmax1,rho_))

      ! Energy in the ghost cell ignores contribution from wave energy TODO: Figure out why this is commom and what it means
      w(ixOmax1,e_) = Pin(ixOmax1)/(whiski_gamma-1) + 0.5d0*(w(ixOmax1,&
         mag(1))**2 + w(ixOmax1,mag(2))**2 + w(ixOmax1,&
         mag(3))**2) + 0.5d0*(w(ixOmax1,mom(1))**2 + w(ixOmax1,&
         mom(2))**2 + w(ixOmax1,mom(3))**2)/w(ixOmax1,rho_) + w(ixOmax1,&
         wkplus_) + w(ixOmax1,wkminus_) + w(ixOmax1,wAplus_) + w(ixOmax1,&
         wAminus_) 

      ! Arbitrary again when the grid spacing is equal
      h1 = x(ixOmax1,1) - x(ixOmin1,1)
      
      ! Pressure update with constant gravity extends the HSE into the ghost cells again
      Pin(ixOmin1) = pth(ixOmax1+1) - 2*h1*usr_grav*w(ixOmax1,rho_)
      
      w(ixOmin1,rho_) = w(ixOmax1+1,rho_) - 2*h1*usr_grav*w(ixOmax1,&
         rho_)**2.d0/Pin(ixOmax1)

      Tmp(ixOmin1) = Pin(ixOmin1)/(w(ixOmin1,rho_))

      ! Energy in ghost cell, same todo as before
      w(ixOmin1,e_) = Pin(ixOmin1)/(whiski_gamma-1) + 0.5d0*(w(ixOmin1,&
         mag(1))**2 + w(ixOmin1,mag(2))**2 + w(ixOmin1,&
         mag(3))**2) + 0.5d0*(w(ixOmin1,mom(1))**2 + w(ixOmin1,&
         mom(2))**2 + w(ixOmin1,mom(3))**2)/w(ixOmin1,rho_) + w(ixOmin1,&
         wkplus_) + w(ixOmin1,wkminus_) + w(ixOmin1,wAplus_) + w(ixOmin1,&
         wAminus_)
     
    case (2) ! Upper radial boundary

     if (iprob==0) then

      !pre-tabulated data
       if (first) then
         xdist = x(ixOmin1,1)
         call findindex(xdist, fsize, rdist, ind1)
         xdist = x(ixOmax1,1)
         call findindex(xdist, fsize, rdist, ind2)
         first = .false.
       endif
        w(ixOmin1,rho_) = rho(ind1)
        w(ixOmin1,p_) = p(ind1)
        w(ixOmin1,mom(1)) = vr(ind1)
        w(ixOmax1,rho_) = rho(ind2)
        w(ixOmax1,p_) = p(ind2)
        w(ixOmax1,mom(1)) = vr(ind2)
      
       w(ixOmin1,mom(2:3)) = w(ixOmin1-1,mom(2:3))
       w(ixOmax1,mom(2:3)) = w(ixOmin1-1,mom(2:3))
      
      call whiski_to_conserved(ixImin1,ixImax1,ixOmin1,ixOmax1,w,x)
     else if (iprob==1) then
      ixIMmin1=ixOmin1-2;ixIMmax1=ixOmin1-1;

      !w(ixOmax1^%1ixO^S,mag(1)) = w(ixOmax1+1^%1ixO^S,mag(1)) 
      !w(ixOmin1^%1ixO^S,mag(1)) = w(ixOmax1+1^%1ixO^S,mag(1))

      w(ixOmin1,mom(1)) = w(ixOmin1-1,mom(1))
      w(ixOmax1,mom(1)) = w(ixOmin1-1,mom(1))

      w(ixOmin1,wkminus_) = w(ixOmin1-1,wkminus_)
      w(ixOmax1,wkminus_) = w(ixOmin1-1,wkminus_)

      w(ixOmin1,wkplus_) = w(ixOmin1-1,wkplus_)
      w(ixOmax1,wkplus_) = w(ixOmin1-1,wkplus_)

      w(ixOmin1,wAminus_) = w(ixOmin1-1,wAminus_)
      w(ixOmax1,wAminus_) = w(ixOmin1-1,wAminus_)

      w(ixOmin1,wAplus_) = 0.d0! 5.d0*4.d-4
      w(ixOmax1,wAplus_) = 0.d0! 5.d0*4.d-4 

      call whiski_get_pthermal(w,x,ixImin1,ixImax1,ixIMmin1,ixIMmax1,pth)

      h1 = x(ixOmax1,1) - x(ixOmin1,1)
       
      Pin(ixOmin1) = pth(ixOmin1-2) + usr_grav*(SRadius/x(ixOmin1-1,&
         1))**2*2.d0*h1*w(ixOmin1-1,rho_)
  
      w(ixOmin1,rho_) = w(ixOmin1-2,rho_) + 2*h1*usr_grav*(SRadius/x(ixOmin1-1,&
         1))**2*w(ixOmin1-1,rho_)**2.d0/pth(ixOmin1-1)

      Tmp(ixOmin1) = Pin(ixOmin1)/w(ixOmin1,rho_)

      ! Energy in the ghost cells does include wave energy TODO: Why now ok here and not earlier?    
      w(ixOmin1,e_) = Pin(ixOmin1)/(whiski_gamma-1) + 0.5d0*(w(ixOmin1,&
         mag(1))**2 + w(ixOmin1,mag(2))**2 + w(ixOmin1,&
         mag(3))**2) + 0.5d0*(w(ixOmin1,mom(1))**2 + w(ixOmin1,&
         mom(2))**2 + w(ixOmin1,mom(3))**2)/w(ixOmin1,rho_) + w(ixOmin1,&
         wkplus_) + w(ixOmin1,wkminus_) + w(ixOmin1,wAplus_) + w(ixOmin1,&
         wAminus_)

      Pin(ixOmax1) = pth(ixOmin1-1) + usr_grav*(SRadius/x(ixOmin1,&
         1))**2*(x(ixOmax1,1)-x(ixOmin1-1,1))*w(ixOmin1,rho_)
      
      w(ixOmax1,rho_) = w(ixOmin1-1,rho_) + &
         2.d0*h1*usr_grav*(SRadius/x(ixOmin1-1,1))**2*w(ixOmin1,&
         rho_)**2.d0/Pin(ixOmin1)

      Tmp(ixOmax1) = Pin(ixOmax1)/w(ixOmax1,rho_)
      
      w(ixOmax1,e_) = Pin(ixOmax1)/(whiski_gamma-1) + 0.5d0*(w(ixOmax1,&
         mag(1))**2 + w(ixOmax1,mag(2))**2 + w(ixOmax1,&
         mag(3))**2) + 0.5d0*(w(ixOmax1,mom(1))**2 + w(ixOmax1,&
         mom(2))**2 + w(ixOmax1,mom(3))**2)/w(ixOmax1,rho_) + w(ixOmax1,&
         wkplus_) + w(ixOmax1,wkminus_) + w(ixOmax1,wAplus_) + w(ixOmax1,&
         wAminus_) 

      endif
    case default
       call mpistop("Special boundary is not defined for this region")
    end select
    
  end subroutine specialbound_usr

  subroutine usrprocess_global(iit,qt)
    integer, intent(in)          :: iit
    double precision, intent(in) :: qt

    double precision :: davgrho, avgrho_pe
    integer:: iigrid, igrid, count
   
    avgrho_pe = 0.d0
    davgrho = 0.d0
    count = 0
    do iigrid=1,igridstail; igrid=igrids(iigrid);
       dxlevel(1)=rnode(rpdx1_,igrid);
       block=>ps(igrid)
       if (ps(igrid)%is_physical_boundary(1)) then
         count = count + 1
         call usrprocess_grid(ixGlo1,ixGhi1,ixMlo1,ixMhi1,qt,ps(igrid)%w,&
            ps(igrid)%x,avgrho_pe)
         davgrho = davgrho + avgrho_pe
       endif
    end do
    if (count/=0) davgrho = davgrho/count
    call MPI_ALLREDUCE(davgrho,avgrho,1,MPI_DOUBLE_PRECISION,MPI_SUM,icomm,&
       ierrmpi)

  end subroutine usrprocess_global
 
  subroutine usrprocess_grid(ixImin1,ixImax1,ixOmin1,ixOmax1,qt,w,x,avgrho_pe)
    integer, intent(in)             :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in)    :: qt,x(ixImin1:ixImax1,1:ndim)
    double precision, intent(inout) :: w(ixImin1:ixImax1,1:nw)
   
    double precision :: avgrho_pe

    avgrho_pe = w(3,rho_)
    
  end subroutine usrprocess_grid
  subroutine gravity(ixImin1,ixImax1,ixOmin1,ixOmax1,wCT,x,gravity_field)
    integer, intent(in)             :: ixImin1,ixImax1, ixOmin1,ixOmax1
    double precision, intent(in)    :: x(ixImin1:ixImax1,1:ndim)
    double precision, intent(in)    :: wCT(ixImin1:ixImax1,1:nw)
    double precision, intent(out)   :: gravity_field(ixImin1:ixImax1,ndim)

    double precision                :: ggrid(ixImin1:ixImax1)

    gravity_field=0.d0
    call getggrav(ggrid,ixImin1,ixImax1,ixOmin1,ixOmax1,x)
    gravity_field(ixOmin1:ixOmax1,1)=ggrid(ixOmin1:ixOmax1)

  end subroutine gravity

  subroutine getggrav(ggrid,ixImin1,ixImax1,ixOmin1,ixOmax1,x)
    integer, intent(in)             :: ixImin1,ixImax1, ixOmin1,ixOmax1
    double precision, intent(in)    :: x(ixImin1:ixImax1,1:ndim)
    double precision, intent(out)   :: ggrid(ixImin1:ixImax1)

    ggrid(ixOmin1:ixOmax1)=usr_grav*(SRadius/x(ixOmin1:ixOmax1,1))**2

  end subroutine

  subroutine special_source(qdt,ixImin1,ixImax1,ixOmin1,ixOmax1,iwmin,iwmax,&
     qtC,wCT,qt,w,x)
    integer, intent(in) :: ixImin1,ixImax1, ixOmin1,ixOmax1, iwmin,iwmax
    double precision, intent(in) :: qdt, qtC, qt
    double precision, intent(in) :: x(ixImin1:ixImax1,1:ndim),&
        wCT(ixImin1:ixImax1,1:nw)
    double precision, intent(inout) :: w(ixImin1:ixImax1,1:nw)
    integer :: ix1
    double precision :: pth(ixOmin1:ixOmax1)

    double precision :: lQgrid(ixImin1:ixImax1),bQgrid(ixImin1:ixImax1)

    ! add global background heating bQ
    call getbQ(bQgrid,ixImin1,ixImax1,ixOmin1,ixOmax1,qtC,wCT,x)
    w(ixOmin1:ixOmax1,e_)=w(ixOmin1:ixOmax1,e_)+qdt*bQgrid(ixOmin1:ixOmax1)

  end subroutine special_source

  subroutine getbQ(bQgrid,ixImin1,ixImax1,ixOmin1,ixOmax1,qt,w,x)
    use mod_random
  ! calculate background heating bQ
    integer, intent(in) :: ixImin1,ixImax1, ixOmin1,ixOmax1
    double precision, intent(in) :: qt, x(ixImin1:ixImax1,1:ndim),&
        w(ixImin1:ixImax1,1:nw)

    double precision :: bQgrid(ixImin1:ixImax1), pth(ixImin1:ixImax1),&
        Tmp(ixOmin1:ixOmax1), tau(ixOmin1:ixOmax1)
    double precision, save :: qt0 = 0.0, fqt = 0.0, rr(50)

    bQgrid(ixOmin1:ixOmax1) = 0.0d0*bQ0*dexp(-(x(ixOmin1:ixOmax1,&
       1)-xprobmin1)/(Heatscale/unit_length))*0.5d0*(1-tanh((qt-&
       2.5d0)/0.25d0))

  end subroutine getbQ

  subroutine get_zeta(w,x,ixImin1,ixImax1,ixOmin1,ixOmax1,zeta)
    use mod_global_parameters
    integer, intent(in)           :: ixImin1,ixImax1, ixOmin1,ixOmax1
    double precision, intent(in)  :: w(ixImin1:ixImax1,1:nw),x(ixImin1:ixImax1,&
       1:ndim)
    double precision, intent(out) :: zeta(ixImin1:ixImax1)
    double precision :: zeta0 = 3.0d0
    
    !zeta(ixI^S) = zeta0*exp(-(x(ixI^S,1)-xprobmin1)/5.d0)
    zeta(ixImin1:ixImax1) = (zeta0-1.d0)*exp(-(x(ixImin1:ixImax1,&
       1)-xprobmin1)/5.d0)+1.d0
    !where(zeta(ixI^S) < 1.d0)
    !  zeta(ixI^S) = 1.d0
    !end where

  end subroutine get_zeta

  subroutine specialvar_output(ixImin1,ixImax1,ixOmin1,ixOmax1,w,x,normconv)
  ! this subroutine can be used in convert, to add auxiliary variables to the
  ! converted output file, for further analysis using tecplot, paraview, ....
  ! these auxiliary values need to be stored in the nw+1:nw+nwauxio slots
  ! the array normconv can be filled in the (nw+1:nw+nwauxio) range with
  ! corresponding normalization values (default value 1)
    use mod_radiative_cooling
    use mod_whiski_phys
    integer, intent(in)                :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in)       :: x(ixImin1:ixImax1,1:ndim)
    double precision                   :: w(ixImin1:ixImax1,nw+nwauxio)
    double precision                   :: normconv(0:nw+nwauxio)
    double precision                :: ggrid(ixImin1:ixImax1)

    double precision :: pth(ixImin1:ixImax1),B2(ixImin1:ixImax1),&
       tmp2(ixImin1:ixImax1),dRdT(ixImin1:ixImax1)
    double precision :: ens(ixImin1:ixImax1),divb(ixImin1:ixImax1),&
       wlocal(ixImin1:ixImax1,1:nw)
    double precision :: Btotal(ixImin1:ixImax1,1:ndir),curlvec(ixImin1:ixImax1,&
       1:ndir), zeta(ixImin1:ixImax1), radius(ixImin1:ixImax1),&
        Lperp_AW(ixImin1:ixImax1), Lperp(ixImin1:ixImax1),&
        Gamma_plus(ixImin1:ixImax1), Gamma_minus(ixImin1:ixImax1)
    double precision :: Te(ixImin1:ixImax1),tco_local
    double precision, dimension(ixImin1:ixImax1,1:ndim) :: gradT, bunitvec
    integer :: idirmin,idir,ix1
    logical :: lrlt(ixImin1:ixImax1)

    wlocal(ixImin1:ixImax1,1:nw)=w(ixImin1:ixImax1,1:nw)
    ! output temperature
    call whiski_get_pthermal(wlocal,x,ixImin1,ixImax1,ixImin1,ixImax1,pth)
    Te(ixImin1:ixImax1)=pth(ixImin1:ixImax1)/w(ixImin1:ixImax1,rho_)
    w(ixOmin1:ixOmax1,nw+1)=Te(ixOmin1:ixOmax1)

    do idir=1,ndir
      if(B0field) then
        Btotal(ixImin1:ixImax1,idir)=w(ixImin1:ixImax1,&
           mag(idir))+block%B0(ixImin1:ixImax1,idir,0)
      else
        Btotal(ixImin1:ixImax1,idir)=w(ixImin1:ixImax1,mag(idir))
      endif
    end do
    ! B^2
    B2(ixOmin1:ixOmax1)=sum((Btotal(ixOmin1:ixOmax1,:))**2,dim=ndim+1)
      
    ! output Alfven wave speed B/sqrt(rho)
    w(ixOmin1:ixOmax1,nw+2)=dsqrt(B2(ixOmin1:ixOmax1)/w(ixOmin1:ixOmax1,rho_))

    ! output divB1
    call get_divb(wlocal,ixImin1,ixImax1,ixOmin1,ixOmax1,divb)
    w(ixOmin1:ixOmax1,nw+3)=divb(ixOmin1:ixOmax1)
    ! output the plasma beta p*2/B**2
    w(ixOmin1:ixOmax1,nw+4)=pth(ixOmin1:ixOmax1)*two/B2(ixOmin1:ixOmax1)
    ! output heating rate
    call getbQ(ens,ixImin1,ixImax1,ixOmin1,ixOmax1,global_time,wlocal,x)
    w(ixOmin1:ixOmax1,nw+5)=ens(ixOmin1:ixOmax1)
    ! store the cooling rate 
    if(whiski_radiative_cooling)call getvar_cooling(ixImin1,ixImax1,ixOmin1,&
       ixOmax1,wlocal,x,ens,rc_fl)
    w(ixOmin1:ixOmax1,nw+6)=ens(ixOmin1:ixOmax1)

    ! store current
    call get_current(wlocal,ixImin1,ixImax1,ixOmin1,ixOmax1,idirmin,curlvec)
    do idir=1,ndir
      w(ixOmin1:ixOmax1,nw+6+idir)=curlvec(ixOmin1:ixOmax1,idir)
    end do

    w(ixOmin1:ixOmax1,nw+10) = w(ixOmin1:ixOmax1,mag(1)) !> perturbation: always zero in 1D as are the others
    w(ixOmin1:ixOmax1,nw+11) = w(ixOmin1:ixOmax1,mag(2))
    w(ixOmin1:ixOmax1,nw+12) = w(ixOmin1:ixOmax1,mag(3))
    
    w(ixOmin1:ixOmax1,nw+13) = w(ixOmin1:ixOmax1,mom(1))/w(ixOmin1:ixOmax1,&
       rho_)
    w(ixOmin1:ixOmax1,nw+14) = w(ixOmin1:ixOmax1,mom(2))/w(ixOmin1:ixOmax1,&
       rho_)
    w(ixOmin1:ixOmax1,nw+15) = w(ixOmin1:ixOmax1,mom(3))/w(ixOmin1:ixOmax1,&
       rho_)

    !call getggrav(ggrid,ixI^L,ixO^L,x)

    Lperp_AW(ixOmin1:ixOmax1) = (1.0d10/6.961d10) * (1.0d0 / &
       Btotal(ixOmin1:ixOmax1,1))**0.5d0 
    Gamma_plus(ixOmin1:ixOmax1) = (2.0d0 / Lperp_AW(ixOmin1:ixOmax1)) * &
       (w(ixOmin1:ixOmax1, wAminus_)/w(ixOmin1:ixOmax1,rho_))**0.5d0
    Gamma_minus(ixOmin1:ixOmax1) = (2.0d0 / Lperp_AW(ixOmin1:ixOmax1)) * &
       (w(ixOmin1:ixOmax1, wAplus_)/w(ixOmin1:ixOmax1,rho_))**0.5d0

    w(ixOmin1:ixOmax1,nw+16) = Gamma_plus(ixOmin1:ixOmax1)*w(ixOmin1:ixOmax1,&
       wAplus_) + Gamma_minus(ixOmin1:ixOmax1)*w(ixOmin1:ixOmax1,wAminus_)
    
    call get_zeta(w,x,ixImin1,ixImax1,ixOmin1,ixOmax1,zeta)

    radius(ixOmin1:ixOmax1) = 1.d8/unit_length * &
       ((Busr/unit_magneticfield)/Btotal(ixOmin1:ixOmax1,1))**0.5d0

    Lperp(ixOmin1:ixOmax1) = (zeta(ixOmin1:ixOmax1) + 1.d0 - &
       ff)**(3.d0/2.d0)/(1.d0 - ff**(5.d0/2.d0))/(zeta(ixOmin1:ixOmax1) - &
       1.d0)*3.1622776*(ff*dpi)**0.5d0*radius(ixOmin1:ixOmax1) 
                
    w(ixOmin1:ixOmax1,nw+17) = w(ixOmin1:ixOmax1,&
       wkplus_)**(3.d0/2.d0)/(w(ixOmin1:ixOmax1,&
       rho_)*(1+ff*zeta(ixOmin1:ixOmax1)-ff)**(-&
       1.d0))**0.5d0/Lperp(ixOmin1:ixOmax1) + w(ixOmin1:ixOmax1,&
       wkminus_)**(3.d0/2.d0)/(w(ixOmin1:ixOmax1,&
       rho_)*(1+ff*zeta(ixOmin1:ixOmax1)-ff)**(-&
       1.d0))**0.5d0/Lperp(ixOmin1:ixOmax1)

  end subroutine specialvar_output

  subroutine specialvarnames_output(varnames)
  ! newly added variables need to be concatenated with the w_names/primnames string
    character(len=*) :: varnames
      
varnames='Te Alfv divB beta bQ rad j1 j2 j3 br bphi bth vr vphi vth Qaw Qk'

  end subroutine specialvarnames_output

  subroutine specialset_B0(ixImin1,ixImax1,ixOmin1,ixOmax1,x,wB0)
  ! Here add a time-independent background magnetic field
    integer, intent(in)           :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in)  :: x(ixImin1:ixImax1,1:ndim)
    double precision, intent(inout) :: wB0(ixImin1:ixImax1,1:ndir)

    wB0(ixOmin1:ixOmax1,1)=B0*x(ixOmin1:ixOmax1,1)**(-2.d0)
    wB0(ixOmin1:ixOmax1,2)=0.d0
    wB0(ixOmin1:ixOmax1,3)=0.d0

  end subroutine specialset_B0
  
  subroutine specialset_J0(ixImin1,ixImax1,ixOmin1,ixOmax1,x,wJ0)
  ! Here add a time-independent background current density 
    integer, intent(in)           :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in)  :: x(ixImin1:ixImax1,1:ndim)
    double precision, intent(inout) :: wJ0(ixImin1:ixImax1,7-2*ndir:ndir)

    wJ0(ixOmin1:ixOmax1,1)= 0.d0
    wJ0(ixOmin1:ixOmax1,2)= 0.d0
    wJ0(ixOmin1:ixOmax1,3)= 0.d0

  end subroutine specialset_J0
end module mod_usr
