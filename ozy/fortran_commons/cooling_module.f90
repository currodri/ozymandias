!--------------------------------------------------------------------------
! ozymandias:cooling_module.f90
!--------------------------------------------------------------------------
!
! MODULE: cooling_module
!
!> @author F. Rodriguez Montero
!
!> @brief 
!> types and routines useful for the reading of the cooling curve of
!> RAMSES.
!
!> @details  
!> define hydroID, amr_info, sim_info and level derived types, as well
!> as functions for the initial setup of AMR and HYDRO data.
! 
!
!> @date 22/3/2022   0.1 fortran routines for ozymandias
!--------------------------------------------------------------------------
module cooling_module
    use local
    use constants, only: XH, kBoltzmann

    type cooling_table
        integer::n1
        integer::n2
        real(kind=8),dimension(:)    ,allocatable::nH
        real(kind=8),dimension(:)    ,allocatable::T2
        real(kind=8),dimension(:,:)  ,allocatable::cool
        real(kind=8),dimension(:,:)  ,allocatable::heat
        real(kind=8),dimension(:,:)  ,allocatable::cool_com
        real(kind=8),dimension(:,:)  ,allocatable::heat_com
        real(kind=8),dimension(:,:)  ,allocatable::metal
        real(kind=8),dimension(:,:)  ,allocatable::cool_prime
        real(kind=8),dimension(:,:)  ,allocatable::heat_prime
        real(kind=8),dimension(:,:)  ,allocatable::cool_com_prime
        real(kind=8),dimension(:,:)  ,allocatable::heat_com_prime
        real(kind=8),dimension(:,:)  ,allocatable::metal_prime
        real(kind=8),dimension(:,:)  ,allocatable::mu
        real(kind=8),dimension(:,:,:),allocatable::n_spec
    end type cooling_table

    type(cooling_table)::ctable
    ! Utilisation de table%n_spec si necessaire
    logical, parameter :: if_species_abundances=.true.
    logical, parameter :: self_shielding=.true.
    ! Les parametres de la table par defaut
    integer,parameter     :: nbin_T_fix=101
    integer,parameter     :: nbin_n_fix=161
    real(kind=8),parameter:: nH_min_fix=1.d-10
    real(kind=8),parameter:: nH_max_fix=1.d+6
    real(kind=8),parameter:: T2_min_fix=1.d-2
    real(kind=8),parameter:: T2_max_fix=1.d+9

    real(kind=8):: logT2max,dlog_nH,dlog_T2,h,h2,h3,precoeff
    private::find_in_table,rate_and_slope,logT2max_table,linear

    contains
    subroutine retrieve_table(repository,mytable)
        implicit none
        character(128), intent(in) :: repository
        type(cooling_table),intent(inout) :: mytable

        call read_cool(repository)
        mytable = ctable
    end subroutine retrieve_table
  
    subroutine read_cool(filename)
        implicit none
        character(LEN=128)::filename
        open(unit=15,file=TRIM(filename),form='unformatted')
        ! Get size of table
        read(15)ctable%n1,ctable%n2

        ! Allocate cooling table
        if(.not.allocated(ctable%cool)) then
            allocate(ctable%cool(ctable%n1,ctable%n2))
            allocate(ctable%heat(ctable%n1,ctable%n2))
            allocate(ctable%cool_com(ctable%n1,ctable%n2))
            allocate(ctable%heat_com(ctable%n1,ctable%n2))
            allocate(ctable%metal(ctable%n1,ctable%n2))
            allocate(ctable%cool_prime(ctable%n1,ctable%n2))
            allocate(ctable%heat_prime(ctable%n1,ctable%n2))
            allocate(ctable%cool_com_prime(ctable%n1,ctable%n2))
            allocate(ctable%heat_com_prime(ctable%n1,ctable%n2))
            allocate(ctable%metal_prime(ctable%n1,ctable%n2))
            allocate(ctable%mu  (ctable%n1,ctable%n2))
            allocate(ctable%nH  (1:ctable%n1))
            allocate(ctable%T2  (1:ctable%n2))
            if (if_species_abundances) allocate(ctable%n_spec(ctable%n1,ctable%n2,1:6))
        endif

        ! And read values
        read(15)ctable%nH
        read(15)ctable%T2
        read(15)ctable%cool
        read(15)ctable%heat
        read(15)ctable%cool_com
        read(15)ctable%heat_com
        read(15)ctable%metal
        read(15)ctable%cool_prime
        read(15)ctable%heat_prime
        read(15)ctable%cool_com_prime
        read(15)ctable%heat_com_prime
        read(15)ctable%metal_prime
        read(15)ctable%mu
        if (if_species_abundances) read(15)ctable%n_spec
        close(15)

        ! Some initialisations
        logT2max=log10(T2_max_fix)
        dlog_nH=dble(ctable%n1-1)/(ctable%nH(ctable%n1)-ctable%nH(1))
        dlog_T2=dble(ctable%n2-1)/(ctable%T2(ctable%n2)-ctable%T2(1))
        h=1d0/dlog_T2
        h2=h*h
        h3=h2*h
        precoeff=2d0*XH/(3d0*kBoltzmann)
    end subroutine read_cool

    subroutine find_in_table(nH,T2,i_nH,i_T2,w1H,w2H,yy,boost)
        ! Place a cell in the table: indices, weights in density, and distance
        ! in log(T/mu) from the lower temperature. boost is the factor by which
        ! RAMSES raises the density when gas shields itself from the UV.
        implicit none
        real(kind=8),intent(in)::nH,T2
        integer,intent(out)::i_nH,i_T2
        real(kind=8),intent(out)::w1H,w2H,yy,boost
        real(kind=8)::facH,facT,dlog_nH,dlog_T2

        if(self_shielding)then
            boost=MAX(exp(-nH/0.01),1.0D-20)
        else
            boost=1.0D0
        endif
        dlog_nH = dble(ctable%n1-1)/(ctable%nH(ctable%n1)-ctable%nH(1))
        dlog_T2 = dble(ctable%n2-1)/(ctable%T2(ctable%n2)-ctable%T2(1))
        facH = MIN(MAX(log10(nH/boost),ctable%nH(1)),ctable%nH(ctable%n1))
        i_nH = MIN(MAX(int((facH-ctable%nH(1))*dlog_nH)+1,1),ctable%n1-1)
        facT = MIN(MAX(log10(T2),ctable%T2(1)),ctable%T2(ctable%n2))
        i_T2 = MIN(MAX(int((facT-ctable%T2(1))*dlog_T2)+1,1),ctable%n2-1)
        w1H = (ctable%nH(i_nH+1)-facH)*dlog_nH
        w2H = (facH-ctable%nH(i_nH  ))*dlog_nH
        yy = facT - ctable%T2(i_T2)
    end subroutine find_in_table

    subroutine rate_and_slope(table,slope,i_nH,i_T2,w1H,w2H,yy,T2,rate,rate_prime)
        ! Cubic interpolation of a rate, as RAMSES does it: linear in log(nH),
        ! cubic in log(T/mu) through the values and slopes of the table.
        ! rate_prime is the derivative of the rate with respect to T/mu.
        implicit none
        real(kind=8),dimension(:,:),intent(in)::table,slope
        integer,intent(in)::i_nH,i_T2
        real(kind=8),intent(in)::w1H,w2H,yy,T2
        real(kind=8),intent(out)::rate,rate_prime
        real(kind=8)::h,fa,fb,fprimea,fprimeb,alpha,beta,gamma

        h = ctable%T2(i_T2+1)-ctable%T2(i_T2)
        fa      = table(i_nH,i_T2  )*w1H + table(i_nH+1,i_T2  )*w2H
        fb      = table(i_nH,i_T2+1)*w1H + table(i_nH+1,i_T2+1)*w2H
        fprimea = slope(i_nH,i_T2  )*w1H + slope(i_nH+1,i_T2  )*w2H
        fprimeb = slope(i_nH,i_T2+1)*w1H + slope(i_nH+1,i_T2+1)*w2H
        alpha = fprimea
        beta  = 3d0*(fb-fa)/h**2 - (2d0*fprimea+fprimeb)/h
        gamma = (fprimea+fprimeb)/h**2 - 2d0*(fb-fa)/h**3
        rate = 10d0**(fa+alpha*yy+beta*yy**2+gamma*yy**3)
        rate_prime = rate/T2*(alpha+2d0*beta*yy+3d0*gamma*yy**2)
    end subroutine rate_and_slope

    subroutine solve_net_cooling(nH,T2,zsolar,lambda,lambda_prime)
        ! Cooling minus heating, per nH^2 [erg cm^3/s]
        ! nH [H/cc], T2 [T/mu in Kelvin], Zsolar [metallicity in Zsun]
        implicit none
        real(kind=8),intent(in)::nH,T2,zsolar
        real(kind=8),intent(out)::lambda,lambda_prime
        real(kind=8)::heat,heat_prime

        call solve_cooling(nH,T2,zsolar,lambda,lambda_prime)
        if(log10(T2).le.logT2max_table())then
            call solve_heating(nH,T2,zsolar,heat,heat_prime)
            lambda = lambda-heat
            lambda_prime = lambda_prime-heat_prime
        endif
    end subroutine solve_net_cooling

    subroutine solve_cooling(nH,T2,zsolar,lambda,lambda_prime)
        ! nH [H/cc], T2 [T/mu in Kelvin], Zsolar [metallicity in Zsun]
        implicit none
        real(kind=8),intent(in)::nH,T2,zsolar
        real(kind=8),intent(out)::lambda,lambda_prime
        integer::i_nH,i_T2
        real(kind=8)::w1H,w2H,yy,boost
        real(kind=8)::cool,cool_com,metal,cool_prime,cool_com_prime,metal_prime

        if(log10(T2).le.logT2max_table())then
            call find_in_table(nH,T2,i_nH,i_T2,w1H,w2H,yy,boost)
            call rate_and_slope(ctable%cool,ctable%cool_prime,i_nH,i_T2,w1H,w2H,yy,T2,cool,cool_prime)
            call rate_and_slope(ctable%cool_com,ctable%cool_com_prime,i_nH,i_T2,w1H,w2H,yy,T2,cool_com,cool_com_prime)
            call rate_and_slope(ctable%metal,ctable%metal_prime,i_nH,i_T2,w1H,w2H,yy,T2,metal,metal_prime)
            lambda = cool+zsolar*metal+cool_com/nH
            lambda_prime = cool_prime+zsolar*metal_prime+cool_com_prime/nH
        else
            ! Free-free emission
            lambda = 1.42*1d-27*sqrt(T2)*1.1
            lambda_prime = lambda/2./T2
        endif
    end subroutine solve_cooling

    subroutine solve_heating(nH,T2,zsolar,lambda,lambda_prime)
        ! nH [H/cc], T2 [T/mu in Kelvin], Zsolar [metallicity in Zsun]
        implicit none
        real(kind=8),intent(in)::nH,T2,zsolar
        real(kind=8),intent(out)::lambda,lambda_prime
        integer::i_nH,i_T2
        real(kind=8)::w1H,w2H,yy,boost
        real(kind=8)::heat,heat_com,heat_prime,heat_com_prime

        lambda = 0d0; lambda_prime = 0d0
        if(log10(T2).gt.logT2max_table())return
        call find_in_table(nH,T2,i_nH,i_T2,w1H,w2H,yy,boost)
        call rate_and_slope(ctable%heat,ctable%heat_prime,i_nH,i_T2,w1H,w2H,yy,T2,heat,heat_prime)
        call rate_and_slope(ctable%heat_com,ctable%heat_com_prime,i_nH,i_T2,w1H,w2H,yy,T2,heat_com,heat_com_prime)
        lambda = heat+heat_com/nH
        lambda_prime = heat_prime+heat_com_prime/nH
    end subroutine solve_heating

    real(kind=8) function logT2max_table()
        implicit none
        logT2max_table = log10(T2_max_fix)
    end function logT2max_table

    subroutine solve_mu(nH,T2,local_mu)
        ! nH [H/cc], T2 [T/mu in Kelvin]
        implicit none
        real(kind=8),intent(in)::nH,T2
        real(kind=8),intent(inout)::local_mu
        real(kind=8)::boost
        local_mu = linear(ctable%mu,nH,T2,boost)
    end subroutine solve_mu

    subroutine solve_mu_e(nH,T2,mu_e,gas_fraction)
        ! nH [H/cc], T2 [T/mu in Kelvin]
        implicit none
        real(kind=8),intent(in)::nH,T2
        real(kind=8),intent(inout)::mu_e
        real(kind=8),intent(in),optional::gas_fraction
        real(kind=8)::electrons,local_gas_fraction,boost

        local_gas_fraction = 1d0
        if (present(gas_fraction)) local_gas_fraction = gas_fraction
        ! The table holds the density of electrons at nH/boost
        electrons = 10d0**linear(ctable%n_spec(:,:,1),nH,T2,boost)*boost
        mu_e = nH / MAX(local_gas_fraction * XH * electrons, tiny(1d0))
    end subroutine solve_mu_e

    real(kind=8) function linear(table,nH,T2,boost)
        ! Bilinear interpolation, for tables that come without slopes
        implicit none
        real(kind=8),dimension(:,:),intent(in)::table
        real(kind=8),intent(in)::nH,T2
        real(kind=8),intent(out)::boost
        integer::i_nH,i_T2
        real(kind=8)::w1H,w2H,yy,w2T

        call find_in_table(nH,T2,i_nH,i_T2,w1H,w2H,yy,boost)
        w2T = yy/(ctable%T2(i_T2+1)-ctable%T2(i_T2))
        linear = (table(i_nH,i_T2  )*w1H + table(i_nH+1,i_T2  )*w2H)*(1d0-w2T) + &
               & (table(i_nH,i_T2+1)*w1H + table(i_nH+1,i_T2+1)*w2H)*w2T
    end function linear
end module cooling_module