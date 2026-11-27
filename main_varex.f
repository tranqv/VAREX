!----------------------------------------------------------------------
!
!     VARIATIONAL RYDBERG EXCITON MODEL (VAREX) CODES
!
!     This code performs all numerical calculations for the paper:
!        Variational Approach to Model for Rydberg Excitons
!        in Atomically Thin Semiconductors
!     by 
!        Hoang Ngoc Cam, Tran Vu Dong, Tran Quoc Viet, 
!        Nguyen Quang Hung, and Vladimir A. Osipov.
!
!     1. To compile this code to produce executable program, 
!
!        +  using the gfortran compiler, we perform one of 
!           the following commands: 
!
!           gfortran -O3 main_varex.f  -o a.exe 
!           gfortran -O3 -march=native  main_varex.f  -o a.exe 
!           gfortran -O3 -march=native  main_varex.f -Wunused -o a.exe
!
!        +  using the ifort compiler, we perform one of 
!           the following commands: 
!
!           ifort  -O3 main_varex.f -o a.exe 
!           ifort  -O3 -xHost  main_varex.f -o a.exe 
!
!        Then, we should have the executable program "a.exe".
!
!     2. To read its usage, run the command 
!
!        ./a.exe 
!
!     3. To execute the program, for examples:
!
!        ./a.exe m=0 nmax=15 ivf=0 eps1=4.5 eps2=4.5 d=0.7 eps=15.3 mur=0.2
!        ./a.exe m=1 nmax=15 ivf=0 eps1=4.5 eps2=4.5 d=0.7 eps=15.3 mur=0.2
!        ./a.exe m=0 nmax=15 ivf=1 eps1=4.5 eps2=4.5 d=0.7 eps=15.3 mur=0.2
!        ./a.exe m=1 nmax=15 ivf=1 eps1=4.5 eps2=4.5 d=0.7 eps=15.3 mur=0.2
!       
!     +  Explaining the following command (basic mode):
!       
!        ./a.exe ivf=0 m=0 nmax=11 eps1=3.8 eps2=1.0 d=0.646 eps=16.8 mur=0.35 
!
!        ivf=0          to define the potential functions:
!                       +  ivf=0, V=V_eh,
!                       +  ivf=1, V=V_RK.
!        m=0            to define the index m, e.g., m=0,1,2,..., then  
!                       E_{nm}, R_{nm} are calculated for that m.
!        nmax=11        to define the max index of n, m+1<=n<=nmax
!        eps1=4.5       to define epsilon1=4.5,
!        eps2=4.5       to define epsilon2=4.5, the dielectric constants
!                       of two slabs of other materials.
!        d=0.646        to define the thickness of semiconductor sheet
!        eps=16.8       to define the dielectric constant epsilon=16.8
!        mur=0.35       to define the exciton reduced mass, i.e.: 
!                       mu_r = mur * m_0, where mur is dimensionless quantity.
!
!     +  Explaining more options (advanced mode): 
!        
!        flag_dnm=T     to compare Dnm obtained from two methods
!        flag_ortho=T   to check <Rnm Rnm> for various lambda
!        flag_fobj=T    to check <Rnm H_r Rnm> vs lambda, given m,n
!        flag_ord=T     to check accuracy of <Rnm H_r Rnm>
!        flag_eq7=T     to check Eq. (7) 
!        cname='mose2'  to define d=0.70 epsilon=16.8 mur=0.35
!             ='mos2'             d=0.65 epsilon=15.4 mur=0.275 
!             ='wse2'             d=0.70 epsilon=15.3 mur=0.2   
!             ='ws2'              d=0.70 epsilon=14.0 mur=0.175
!                       cname determines the prefix of output filename. 
!                       By default, cname='varex'. 
!     +  Full list of options can be found in the subroutine read_arg. 
!
!     For ivf=0, m=0, the default case name of output filename 
!     are given by
!        cname='varex'
!     and 
!        varex_output_v0_m0.txt 
!     respectively, where "v0", "m0" stand for the settings:
!        ivf = 0 (the potential function is V=V_eh), and  
!        m = 0.
!-----
!
      program main_varex
!
      use iso_fortran_env, only: 
     $   qp=>real128, 
     $   dp=>real64, 
!!   $   wp=>real32  ! calculations performed with single precision (real*4),
     $   wp=>real64  ! or with double precision (real*8),
!!   $   wp=>real128 ! or with quadruple precision (real*16), but it's slow.
      implicit none
      real(qp), parameter ::
     $   pi_qp = atan(1.0_qp) * 4         != Pi 
      real(wp), parameter ::
     $   pi = real( pi_qp, kind=wp ), 
     $   hbar2_over_2 = 38.09982112_wp,   != hbar^2/(2*m_e) 
     $   e2_over_eps0 = 1439.9645468_wp,  != e^2/(epsilon_0 * 4*pi)
     $   coef_r_kappa = e2_over_eps0**2 / ( 4*hbar2_over_2 )
!
!     where 
!     +  hbar =h/(2*Pi)=1.05457181764616e-34 (Js), the reduced Planck constant
!     +  m_e = 9.1093837139e-31 (kg), the electron rest mass
!     +  h = 6.62607015e-34 (J.s), the exact SI value of Planck's constant
!     +  e = 1.602176634e-19 (C), the elementary charge
!     +  epsilon_0 = 8.8541878188e-12 (F/m), the vacuum permittivity
!     +  1 J  = 6.24150907446076e+18 eV, (from J to eV)
!     +  1 eV = 1E+3 meV, 1 m = 1E+9 nm, pi = 3.14159265358979323846,
!     therefore, 
!     +  hbar^2/(2*m_e) = 6.10426431415186e-39 (J.m^2) 
!                       = 38.0998211096858 (meV.nm^2)
!     +  (e^2)/(epsilon_0*4*Pi) = 2.30707755077835e-28 (J.m) 
!                               = 1439.96454686678 (meV.nm)
!     The manuscript defines epsilon_0 = epsilon_0*4*Pi, where 4*Pi was 
!     ignored for simplicity. But, we must take into account for 
!     numerical calculations. 
!
      integer :: 
     $   nt, m, n, io, ioe, k, j, nb, pmax, nlamb,
     $   io0, ivf, nmax, m_param, n_param, nsteps,
     $   m_inp, n_inp 
      integer, dimension(:), allocatable :: 
     $   m_arr, n_arr
      real(wp), dimension(:), allocatable ::
     $   dnm1, ddnm1, dnm2, ddnm2, nnm, snm, dnm, ddnm, 
     $   anm, bnm, cnm, cnmd1, enm, rnm, b_array,
     $   t, r, r_prime, v,  rw, dw, dnm3, ddnm3, lam_arr 
      real(wp), dimension(:,:), allocatable :: fq  
      real(wp) ::
     $   b, delta1, delta2, reps, reps1, reps2, gamt,  
     $   dtx, gamx, dty, gamy, tol, lambda_l, lambda_u,
     $   dt, lamb_uc, lamb_lc, flamb, w0, c1, c1_org, c2,
     $   alpha, rmur, rd1, rd2, rd, rm0, z0, tmp1, tmp2,  
     $   a_const, kappa, kappa1, dc2, lamb1, lamb2, dlamb, 
     $   lamb_opt, enm_opt, rnm1, a_kappa, dt0, r_kappa,
     $   rr0  
      logical ::
     $   flag_write, flag_b, flag_cnm, flag_enm,
     $   flag_m, flag_n, flag_dnm, flag_ortho, 
     $   flag_fobj, flag_ord, flag_eq7 
      real(8) :: t1, t2, tim
      character(len=7) :: chm, chnmax, chv, chvname  
      character(len=:), allocatable :: 
     $   fnam1, fnam2, cname, chtag, fileout 
!
!     EXECUTABLE STATEMENTS
!
!
      write(*,'(A,/)')
     $ 'VARIATIONAL RYDBERG EXCITON MODEL (VAREX) CODES'
!
!     Default values: (they can be changed thereafter in "read_arg" subroutine)
!
!     Variational Rydberg Exciton Model (VAREX)
      cname = 'varex'  
!
!     epsilon: dielectric constant
      reps  = 15.3_wp 
!
!     d: thickness
      rd  = 0.649_wp
!
!     This dimensionless quantity is to define the exciton reduced 
!     mass, mu_r := rmur * m_0, the exciton reduced mass in ct (2),
!     where m_0 = 9.1093837139e-31(kg) the electron rest mass. 
      rmur  = 0.2_wp
!
!     epsilon_1 and epsilon_2: dielectric constants
      reps1 = 4.5_wp
      reps2 = 4.5_wp 
!
!     Use V = V_eh:  
      ivf = 0 
!
!     Use V = V_RK:
!     ivf = 1 
!
      z0 = 0 
      nmax = 11 
      flag_write = .false. 
      flag_b = .false.
      flag_cnm = .false.
      flag_enm = .false.
      flag_m = .false. 
      flag_n = .false. 
      flag_dnm = .false. 
      flag_ortho = .false. 
      flag_fobj = .false. 
      flag_ord = .false. 
      flag_eq7 = .false. 
      gamx = 1.10_wp 
      gamy = 5.00_wp 
      dtx = 1.0e-5_wp 
      dty = 1.0e-3_wp 
      nb = 1 
      b = 1.0e-3_wp 
      allocate( b_array(nb) )
      b_array = b 
      m = 0
      n = m+1 
      m_inp = m 
      n_inp = n 
      tol = 1.0e-12_wp  
      pmax = 500
      ioe = 9
      io0 = 6 
      nsteps = 12
      dt0 = 1.0e-1_wp
      a_const = 1
      dc2 = 0
      rr0 = -1 
!
!!    to define mesh size for <Rnm H_r Rnm>:
      dt = 2.0e-5_wp 
!!    to define gamma parameter for  <Rnm H_r Rnm>:
      gamt = 3.0_wp  
!
!!    Golden section search boundaries: 
      lambda_l = 1.0e-4_wp
      lambda_u = 20 
!
!
      if ( command_argument_count() .lt. 1 ) then 
         call usage 
         STOP 
      endif 
!
      call read_arg 
!
      m = m_inp
      n = n_inp 
!
      write(chv,'(i7)') ivf   
      chv = trim(adjustl(chv))
!
      write(chm,'(i7)') m_inp 
      chm = trim(adjustl(chm))
!
      write(chnmax,'(i7)') nmax 
      chnmax = trim(adjustl(chnmax)) 
!
      chtag = cname//'_output'//
     $   '_v'//trim(chv)//
     $   '_m'//trim(chm)
!
      fileout = chtag//'.txt'
!
      call evaltime ( 0, tim )
!
      call entry_to_define_grid 
!
      if ( ivf .eq. 0 ) then 
         call prob_cocam_setup_veh  
         chvname = 'V_eh' 
      endif
! 
      if ( ivf .eq. 1 ) then 
         call prob_cocam_setup_vrk  
         chvname = 'V_RK' 
      endif
!
!     Check <Rnm H_r Rnm> vs lambda, for some m,n input:
      if ( flag_fobj ) 
     $   call entry_to_check_rnm_hr_rnm_vs_lambda
!
!     Check the definition of Dnm, Eq. (5):
      if ( flag_b ) 
     $   call entry_to_check_the_def_of_dnm_eq5
! 
!     Check the accuracy of integral approximation for m,n fixed:
      if ( flag_ord ) 
     $   call entry_to_check_the_acc_of_integral_for_m_n_fixed
!
!
!     Calculating D(b) to determine 
!        C(x) = (kappa/reps)*( 1 + D(x) ) 
!     for 
!        x = 2 * rd / a_nm
!        a_nm = Lambda_opt = (n-0.5) * lambda_opt
!     and for every m, n>=m+1.
!
!     To do, we firstly compute the binding energy E_nm:
!
!     Otherwise, 
      if ( .not. flag_enm ) goto 500 
! 
      allocate ( 
     $   anm(nmax), bnm(nmax), cnm(nmax), cnmd1(nmax), 
     $   dnm(nmax), ddnm(nmax), enm(nmax),
     $   nnm(nmax), snm(nmax), rnm(nmax) )
!
      write(*,'(/,A,/)')
     $   'Compute E_nm and a_nm numerically '//
     $   'using Optimization Method (OM):'
!
      call evaltime ( 0, t1 )
!
      m_param = m_inp 
      do j = m_inp+1, nmax
         n_param = j
         call opti_golden_search ( 
     $        lambda_l, lambda_u, tol, lamb_opt, enm_opt )
         enm(j) = enm_opt
         anm(j) = lamb_opt * (n_param - 0.5_wp)
         bnm(j) = 2 * rd / anm(j) 
         dw = exciton_wave_r_nm ( 
     $        m_param, n_param, lamb_opt, r ) 
         rnm(j) = sqrt( dot_product( abs(dw)**2, rw ) * dt )
      enddo 
!
      call evaltime ( 1, t1 )
!
!     Check the accuracy of integral approximation for m,n varied:
      if ( flag_ord ) 
     $   call entry_to_check_the_acc_of_integral_for_m_n_varied
!
!
      write( *,
     $   '(/,6("# ",a20,1x,f12.6,1x,a,/),"# ",a20,1x,i12,1x,a,/,'//
     $        '"# ",a20,1x,a12,1x,a/)' ) 
     $   'd =', rd, 
     $      '[thickness of TMD semiconductor sheet]', 
     $   'epsilon_1 =', reps1, 
     $      '[slap dielectric constant]',
     $   'epsilon_2 =', reps2, 
     $      '[slap dielectric constant]',
     $   'kappa =', kappa, 
     $      '[kappa = (epsilon_1 + epsilon_2)/2]',
     $   'epsilon =', reps, 
     $      '[TMD semiconductor sheet dielectric constant]', 
     $   'mur = mu_r/m_0 =', rmur, 
     $      '[dimensionless exciton reduced mass]', 
     $   'm =', m_inp, 
     $      '[base index of E_nm, for m+1 <= n <= nmax]',
     $   'V =', trim(chvname), '[potential function]' 
!
       write(*, '("# ", a3, 2(1x,a12), 4(1x,a10))') 
     $    'n', 'E_nm (OM)', 'r_nm', 'a_nm', '2d/a_nm', 'C_nm', "C'_nm" 
      do j = m_inp+1, nmax
         write(*, '(i5, 2(1x,f12.5), 2(1x,f10.6), 2(1x,a10))') 
     $      j, enm(j), rnm(j), anm(j), bnm(j), '???', '???'
      enddo 
!
      write(*,'(/,"Elapsed Time:",1x,1pe12.5,1x,"(sec)",/)') t1
!
!
!     Check the orthogonality of Rnm, i.e., we calculate the 
!     integral <Rnm Rnm>, which is known in advance as 1 or 0. 
!     Doing so, we can also verify the accuracy of our 
!     approximation for the integrals:
      if ( flag_ortho ) 
     $   call entry_to_check_the_ortho_of_rnm
!
!     Calculating Dnm, D'nm:
      call entry_to_calculate_dnm
!
!     Calculating Cnm, C'nm, Snm, Nnm:
      call entry_to_calculate_cnm_snm_nnm
!
!     Check the results from different methods computing Dnm and Dnm':
      if ( flag_dnm ) 
     $   call entry_to_compare_diff_methods_for_dnm_ddnm
!
!     Finalize the calculations and write the output:
!
      open ( 
     $   newunit=io, file=fileout, action='write')
!
      write( *,
     $   '(/,6("# ",a20,1x,f12.6,1x,a,/),"# ",a20,1x,i12,1x,a,/,'//
     $        '"# ",a20,1x,a12,1x,a/)' ) 
     $   'd =', rd, 
     $      '[thickness of TMD semiconductor sheet]', 
     $   'epsilon_1 =', reps1, 
     $      '[slap dielectric constant]',
     $   'epsilon_2 =', reps2, 
     $      '[slap dielectric constant]',
     $   'kappa =', kappa, 
     $      '[kappa = (epsilon_1 + epsilon_2)/2]',
     $   'epsilon =', reps, 
     $      '[TMD semiconductor sheet dielectric constant]', 
     $   'mur = mu_r/m_0 =', rmur, 
     $      '[dimensionless exciton reduced mass]', 
     $   'm =', m_inp, 
     $      '[base index of E_nm, for m+1 <= n <= nmax]',
     $   'V =', trim(chvname), '[potential function]' 
      write( io,
     $   '(/,6("# ",a20,1x,f12.6,1x,a,/),"# ",a20,1x,i12,1x,a,/,'//
     $        '"# ",a20,1x,a12,1x,a/)' ) 
     $   'd =', rd,
     $      '[thickness of TMD semiconductor sheet]', 
     $   'epsilon_1 =', reps1, 
     $      '[slap dielectric constant]',
     $   'epsilon_2 =', reps2, 
     $      '[slap dielectric constant]',
     $   'kappa =', kappa, 
     $      '[kappa = (epsilon_1 + epsilon_2)/2]',
     $   'epsilon =', reps, 
     $      '[TMD semiconductor sheet dielectric constant]', 
     $   'mur = mu_r/m_0 =', rmur, 
     $      '[dimensionless exciton reduced mass]', 
     $   'm =', m_inp, 
     $      '[base index of E_nm, for m+1 <= n <= nmax]',
     $   'V =', trim(chvname), '[potential function]' 
!
      write(*, '("# ", a1, 2(1x,a12), 7(1x,a9))') 
     $   'n', 'E_nm (OM)', 'r_nm', 'a_nm', 
     $   'D_nm (4)', "D'_nm",
     $   'C_nm', "C'_nm",
     $   'S_nm (7)', 'N_nm' 
      write(io,'("# ", a1, 2(1x,a12), 7(1x,a9))') 
     $   'n', 'E_nm (OM)', 'r_nm', 'a_nm', 
     $   'D_nm (4)', "D'_nm",
     $   'C_nm', "C'_nm", 
     $   'S_nm (7)', 'N_nm'  
      do j = m_param+1, nmax
         write(*, '(i3, 2(1x,f12.5), 7(1x,f9.5))') 
     $         j, enm(j), rnm(j), anm(j), 
     $         dnm(j), ddnm(j), 
     $         cnm(j), cnmd1(j), 
     $         snm(j), nnm(j)  
         write(io,'(i3, 2(1x,f12.5), 7(1x,f9.5))') 
     $         j, enm(j), rnm(j), anm(j), 
     $         dnm(j), ddnm(j), 
     $         cnm(j), cnmd1(j),
     $         snm(j), nnm(j)  
      enddo 
!
      close(io) 
!
      write(*,'(/,A)') 
     $   'Check '//fileout
!
 500  continue  
!
      call evaltime ( 1, tim )
      write(*,'(/,"Total Elapsed Time:",1x,1pe12.5,1x,"(sec)",/)') 
     $   tim
!
      call entry_to_clean_all_arrays 
      STOP 
!----------------------------------------------------------------------
!
!     Section for subroutines / functions 
!
!----------------------------------------------------------------------
      contains
!----------------------------------------------------------------------
!
!     Main target is to compute S_nm (where I denote by snm the S_nm).
!     This procedure is based on a previous version of the manuscript.
!     However, it is equivalent to the current one, as in eq. (7).
!
      subroutine entry_to_calculate_cnm_snm_nnm
      implicit none 
      real(wp) ::
     $   kapa, coef 
!
!     Herein we denote  
!        C_nm  == cnm   (in this code) == P_nm (in the paper) 
!        C'_nm == cnmd1 (in this code)
!
!     This is the correct setting:
      kapa = kappa
!!    These options are good to try and see what's coming up 
!!    kapa = reps
!!    kapa = 1 
! 
!     The above settings will not change the values of 
!        E_nm, r_nm, a_nm, D_nm, D'_nm, S_nm (in Fig. 4),
!     but it will change 
!        C_nm, C'_nm, N_nm
!     So, it will NOT alter the numerical results of the paper.
!     This calculation for S_nm is always CORRECT for any kappa>0.
!
      write(*,'(A,/)') 
     $   "Calculating Cnm and Cnm' from Dnm and Dnm'."
      coef = kapa / reps
      do j = m_param+1, nmax
         cnm(j)   = coef * ( 1 + dnm(j) ) 
         cnmd1(j) = coef * ddnm(j)  
      enddo 
!
      write(*,'(A,/)') 
     $   "Calculating Nnm and Snm from Cnm and Cnm'."
!
!     a_kappa 
!     = hbar^2 * epsilon0 * kapa / ( mu_r * e^2 )  
!     = ( 2 * ( hbar^2 / 2) /(e^2/epsilon0) )*( kapa / mu_r      )
!     = ( 2 * ( hbar^2 / 2) /(e^2/epsilon0) )*( kapa / (mur*m_0) )
!     = ( 2 * ( hbar^2 / (2*m_0)) /(e^2/epsilon0) )*( kapa / mur )
!               ---------------     ------------
!               hbar2_over_2        e2_over_eps0
!     = constant * kapa 
!
      a_kappa = ( 2 * (hbar2_over_2 / e2_over_eps0) )*(kapa/ rmur) 
!
      do j = m_param+1, nmax
         n_param = j
! 
!        For any n >= m+1, m>=0, 
!           bnm(n) = 2 * rd / anm(n),
!           cnmd1(n) =  C_nm ' ( bnm(n) ).
!        We compute
!           S_nm =-C'_nm( n ) * 2*rd / a_kappa 
!           N_nm = C_nm( n ) * ( 1 + 2*S_nm(n) / (n-1/2) )
!
         snm(j) =-cnmd1(j) * 2*rd / a_kappa 
         nnm(j) = cnm(j)**2 *( 1 + 2*snm(j)/(j-0.5_wp) )
      enddo 
!
!     Since 
!        C'_nm = ( kappa / epsilon ) *  D'_nm
!     we can see that 
!        S_nm =-C'_nm( n ) * 2*rd / a_kappa 
!             =-( kappa / epsilon ) *  D'_nm * 2*rd / a_kappa 
!             =-( kappa / epsilon ) *  D'_nm * 2*rd /(constant*kappa) 
!             =- D'_nm * 2*rd /(constant*epsilon) 
!             =- D'_nm * 2*rd / a_epsilon 
!     This calculation for S_nm is correct for any kappa>0.
!
      if ( .not. flag_eq7 ) return 
!
!***  Check Eq. (7):
!
!     |E_nm| = P_nm^2*(1 + 2*S_nm/(n-1/2))*R_kappa/((n-1/2+S_nm)^2) 
!            = N_nm                       *R_kappa/((n-1/2+S_nm)^2) 
!
!     where 
!
!     R_kappa = ( mu_r* e^4 ) / ( 2 * hbar^2 * epsilon0^2 * kapa^2 )
!             = ( mu_r/ kapa^2)*( (e^2/ epsilon0)^2 /( 4* hbar^2 / 2  ) )
!             = ( mur*m0/kapa^2)*( (e^2/ epsilon0)^2 /( 4* hbar^2 / 2  ) )
!             = ( mur/ kapa^2 )*( (e^2 epsilon0)^2 /( 4* hbar^2/(2*m0) ) )
!             = ( mur/ kapa^2 )*( ( 1439.9645468 )^2 /( 4* 38.09982112 ) )
!             = ( mur/ kapa^2 )* coef_r_kappa
!     
!     We assign kapa = epsilon.
!
      r_kappa = ( rmur / kapa**2 ) * coef_r_kappa
!
      write(*,102) 
     $   'n', '|E_nm| by Opt. Meth.', '|E_nm| by (4)&(7)', 
     $   'Abs. Diff', 
     $   'Rel. Diff'
      do j = m_param+1, nmax
         tmp1 = abs( enm(j) ) 
         tmp2 = nnm(j) * r_kappa /( (j - 0.5_wp + snm(j) )**2 ) 
         write(*,103) 
     $      j, tmp1, tmp2, 
     $      abs(tmp1-tmp2),
     $      abs(tmp1-tmp2) / abs(tmp1)
      enddo 
      return 
  102 format(  a5, 2(2x,a20),    2x, 2(2x,a10) )
  103 format(  i5, 2(2x,e20.12), 2x, 2(2x,e10.2) )
      end subroutine 
!----------------------------------------------------------------------
      subroutine entry_to_check_rnm_hr_rnm_vs_lambda
      implicit none 
!
      write(*,'(/,a,/)')
     $   'Check <Rnm H_r Rnm> vs lambda, for some m,n input' 
!
      write(*,*) 'm, n =', m_inp, n_inp
!
      dlamb = 1.0e-2_wp 
      nlamb = 1000
      lamb1 = 1
      lamb2 = 7
      dlamb = ( lamb2 - lamb1 )/( nlamb - 1) 
!
      write(*,*) 'Lambda1, Lambda2 =', lamb1, lamb2 
      write(*,*) 'nLambda, dLambda =', nlamb, dlamb 
      write(*, '(/, "# ", A26, 2(2x,A26), /, 3(2x,A26) )')
     $   'Lambda_nm = lambda*(n-1/2)', 'lambda', 'f(lambda)',
     $   'Column_1', 'Column_2', 'Column_3'
!
      write(ioe,'("# ", A26, 2(2x,A26) )')
     $   'Lambda_nm = lambda*(n-1/2)', 'lambda', 'f(lambda)'
!
      do k = 1, nlamb
! 
!!       Lambda = lamb_up = (n-1/2)*lamb_lc = (n-1/2)*lambda 
         lamb_uc = lamb1 + (k-1)*dlamb
         lamb_lc = lamb_uc / (n_inp - 0.5_wp)
!
!!       E_mn(lamb_uc) =  
         flamb = f_quot ( m_inp, n_inp, lamb_lc )
!
         write(ioe,'( 3(2x,e26.12) )') 
     $      lamb_uc, lamb_lc, flamb 
      enddo 
!
!     Write ioe in the left-lign mode: 
      write(*,'(/,"Check fort.",i0,/)') ioe 
!
!-----
!
!     Fitting exciton waves to find lambda which minimizes 
!     the function lambda |--> <R_nm(r), H_r R_nm(r)>
!     in this case the energy E_nm(Lambda0) = minimization value, 
!     and 
!        lambda0 = Lambda0 / (n-0.5), 
!        a_nm = Lambda0 = (n-0.5) * lambda0    
!     r(:) is defined on different mesh of t(:).
!
      m_param = m_inp
      n_param = n_inp 
!
      call evaltime ( 0, t1 )
!
      call opti_golden_search ( 
     $     lambda_l, lambda_u, tol, lamb_opt, enm_opt ) 
!
      write(*,102) 
     $   'n', 'lambda_opt', 'a_nm=Lambda_opt', 'E_nm(a_nm)', 'r_nm'
      write(*,103) 
     $   n_param, lamb_opt, lamb_opt*(n-0.5_wp), enm_opt, -1.  
!
      call evaltime ( 1, t1 )
      write(*,'("Elapsed Time:",1x,1pe12.5,1x,"(sec)",/)') t1
!
!
!     Calculating r_nm = sqrt( .lt. r*R_nm, r*R_nm .gt. ):
!     where r(:) and r_prime(:) were defined by "call prob_cocam_setup_veh"
!
      call evaltime ( 0, t1 )
!
      dw = exciton_wave_r_nm ( 
     $     m_inp, n_inp, lamb_opt, r ) 
      rnm1 = sqrt( 
     $       dot_product( abs(dw)**2, rw ) * dt )
!
!     Report to the screen:
!
      write(*,102) 
     $   'n', 'lambda_opt', 'a_nm=Lambda_opt', 'E_nm(a_nm)', 'r_nm'
      write(*,103) 
     $   n_inp, lamb_opt, lamb_opt*(n-0.5_wp), enm_opt, rnm1  
!
      call evaltime ( 1, t1 )
      write(*,'("Elapsed Time:",1x,1pe12.5,1x,"(sec)",/)') t1
      return 
  102 format( a5, 3(2x,a16),   2x, a8 )
  103 format( i5, 3(2x,e16.9), 2x, F8.4, / )
      end subroutine 
!----------------------------------------------------------------------
      subroutine entry_to_check_the_def_of_dnm_eq5
      implicit none 
!
      write(*,'(/,a,/)')
     $   'Check the definition of Dnm, Eq. (5):'
! 
      open(newunit=io, 
     $   file=chtag//'_dnm_vs_b.txt', action='write')
!
      if ( allocated(dnm1 )) deallocate (dnm1 )
      if ( allocated(ddnm1)) deallocate (ddnm1)
      if ( allocated(dnm2 )) deallocate (dnm2 )
      if ( allocated(ddnm2)) deallocate (ddnm2)
      if ( allocated(dnm3 )) deallocate (dnm3 )
      if ( allocated(ddnm3)) deallocate (ddnm3)
!
      allocate ( 
     $   dnm1(nb), ddnm1(nb), 
     $   dnm2(nb), ddnm2(nb), 
     $   dnm3(nb), ddnm3(nb) 
     $   )
!
      call evaltime ( 0, t1 )
!
!     Calculating D_nm from the definition, Eq (5): 
      call calc_dnm_from_definition (
     $     m_inp, n_inp, dtx, dty, b_array, dnm1, ddnm1 )
!
!     Calculating D_nm from the definition, Eq (5), simplified version: 
      call calc_dnm_from_definition_simplified (
     $     m_inp, n_inp, dtx, dty, b_array, dnm2, ddnm2 )
!
!     Calculating D_nm using (4), as eps1=eps2: 
      call calc_dnm_eq4 (  
     $     m_inp, n_inp, b_array, dnm3, ddnm3 )
!
      call evaltime ( 1, t1 )
!
      write(*, '( /,A7, 1x, A12, 2(1x, A18, 1x, A10) )') 
     $   'b', 'D_nm by def', 
     $   'D_nm (5) simp', 'Re. Diff',
     $   'D_nm (4)', 'Re. Diff'
      write(io,'( "# ",A5, 1x, A12, 2(1x, A18, 1x, A10) )') 
     $   'b', 'D_nm by def', 
     $   'D_nm (5) simp', 'Res. Diff',
     $   'D_nm (4)', 'Re. Diff'
!
      do k = 1, nb
         b = b_array(k)
         write(*, '( F7.3, 1x, F12.4, 2(1x, E18.7, 1x, e10.2) )') 
     $      b, dnm1(k), 
     $      dnm2(k), abs(dnm1(k)-dnm2(k))/abs(dnm1(k)),
     $      dnm3(k), abs(dnm1(k)-dnm3(k))/abs(dnm1(k))  
         write(io,'( F7.3, 1x, F12.4, 2(1x, E18.7, 1x, e10.2) )') 
     $      b, dnm1(k), 
     $      dnm2(k), abs(dnm1(k)-dnm2(k))/abs(dnm1(k)),
     $      dnm3(k), abs(dnm1(k)-dnm3(k))/abs(dnm1(k))     
      enddo 
!
      write(*, '( /,A7, 1x, A12, 2(1x, A18, 1x, A10) )') 
     $   'b', "D_nm' by def", 
     $   "D_nm'(5) simp", "Re. Diff",
     $   "D_nm'(4)", "Re. Diff"
!
      write(io,'( "# ",A5, 1x, A12, 2(1x, A18, 1x, A10) )') 
     $   "b", "D_nm' by def", 
     $   "D_nm'(5) simp", "Re. Diff",
     $   "D_nm'(4)", "Re. Diff"
!
      do k = 1, nb
         b = b_array(k)
         write(*, '( F7.3, 1x, F12.4, 2(1x, E18.7, 1x, e10.2) )') 
     $      b, ddnm1(k), 
     $      ddnm2(k), abs(ddnm1(k)-ddnm2(k))/abs(ddnm1(k)),
     $      ddnm3(k), abs(ddnm1(k)-ddnm3(k))/abs(ddnm1(k))  
         write(io,'( F7.3, 1x, F12.4, 2(1x, E18.7, 1x, e10.2) )') 
     $      b, ddnm1(k), 
     $      ddnm2(k), abs(ddnm1(k)-ddnm2(k))/abs(ddnm1(k)),
     $      ddnm3(k), abs(ddnm1(k)-ddnm3(k))/abs(ddnm1(k))     
      enddo 
!
!
      write(*,'(/,"Elapsed Time:",1x,1pe12.5,1x,"(sec)",/)') t1
!
      close(io)
      write(*,'(A)') 
     $   'Check '// chtag//'_dnm_vs_b.txt'
!
      if ( allocated(dnm1 )) deallocate (dnm1 )
      if ( allocated(ddnm1)) deallocate (ddnm1)
      if ( allocated(dnm2 )) deallocate (dnm2 )
      if ( allocated(ddnm2)) deallocate (ddnm2)
      if ( allocated(dnm3 )) deallocate (dnm3 )
      if ( allocated(ddnm3)) deallocate (ddnm3)
      return 
      end subroutine 
!----------------------------------------------------------------------
      subroutine entry_to_check_the_acc_of_integral_for_m_n_fixed
      implicit none 
!
      write(*,'(/,A,/)')  
     $   'Check accuracy of integral approximation for m,n fixed'
!
      allocate ( 
     $   fq( nmax, nsteps ), lam_arr(nmax), 
     $   m_arr(nmax), n_arr(nmax) )
!
      m_arr = m_inp
      n_arr = n_inp 
      do k = 1, nmax
         lam_arr(k) = 2.0_wp / k 
      enddo 
!
!     fq(k,1)   = f(k) + c(k)*  h0    **d(k), for lambda=lambda(k), h0=dt0
!     fq(k,2)   = f(k) + c(k)*( h0/2 )**d(k) 
!     fq(k,3)   = f(k) + c(k)*( h0/4 )**d(k) 
!
!     fq(k,j-1) = f(k) + c(k)*( h0/2**(j-2) )**d(k) 
!     fq(k,j)   = f(k) + c(k)*( h0/2**(j-1) )**d(k) 
!
!     |fq(k,j) - fq(k,j-1)| 
!     =  c(k)*h0**d(k)*( 1/2**((j-2)*d(k)) - 1/2**((j-1)*d(k)) )
!     =  c(k)*h0**d(k)*( 2**d(k) - 1 )/2**((j-1)*d(k)))
!
!     log| fq(k,j) - fq(k,j-1) | 
!     ~ log(c(k)) + d(k)*log(h0) + log( 2**d(k) - 1 ) + (j-1)*d(k) * log(1/2)
!
!     Plot with logscale y axis for  (X,Y) such that 
!        Y(j) = abs( fq(k,j) - fq(k,j-1) ) 
!     vs 
!        X(j) = C0/2**((j-1)*d(k))), for instance, d(k)=4 or d(k)=gamt, forall k
!
      fnam1 = chtag//'_ord_n_fixed.txt'
      open ( newunit=io, 
     $       file=fnam1, status="replace", action='write')
      write(*,'(A)') 'Open '//fnam1
!
      call check_conv_of_f_quot ( 
     $     m_arr, n_arr, dt0, nsteps, lam_arr, fq )
!
      do j = 2, nsteps
         write(*,'('//trim(chnmax)//'e8.1)') 
     $      abs( fq(:,j) - fq(:,j-1) )  
         write(io,'(i5,'//trim(chnmax)//'e15.7)') 
     $      j, max(abs(fq(:,j) - fq(:,j-1)), 1.0e-16_wp)
      enddo 
      close(io) 
      write(*,'(A)') 'Close '//fnam1
      end subroutine 
!----------------------------------------------------------------------
      subroutine entry_to_check_the_acc_of_integral_for_m_n_varied
      implicit none 
! 
      write(*,'(/,A)')  
     $   'Check the accuracy of integral approximation for m,n varied'
!
      m_arr = m_inp 
      n_arr = n_inp 
      do k = m_inp+1, nmax
         n_arr(k) = k
         lam_arr(k) = anm(k) / (k - 0.5_wp)
      enddo 
!
      fnam2 = chtag//'_ord_n_varied.txt'
      open ( newunit=io, 
     $       file=fnam2, status="replace", action='write')
      write(*,'(A)') 'Open '//fnam2
!
      call check_conv_of_f_quot ( 
     $     m_arr, n_arr, dt0, nsteps, lam_arr, fq )
!
      do j = 2, nsteps
         write(*,'('//trim(chnmax)//'e8.1)') 
     $      abs( fq(:,j) - fq(:,j-1) )  
         write(io,'(i5,'//trim(chnmax)//'e15.7)') 
     $      j, max(abs(fq(:,j) - fq(:,j-1)), 1.0e-16_wp )
      enddo 
      close(io)
      write(*,'(A)') 'Close '//fnam2
      return 
      end subroutine 
!----------------------------------------------------------------------
      subroutine entry_to_check_the_ortho_of_rnm
      implicit none 
!
!     Check the orthogonality of Rnm, i.e., we calculate the 
!     integral <Rnm Rnm>, which is known in advance as 1 or 0. 
!     Doing so, we can also verify the accuracy of our 
!     approximation for the integrals.
!
!     Check <Rnm Rnm> for various lambda:
!
      j = m_inp+1
      n_param = j
      lamb_lc = anm(j) /( n_param - 0.5_wp)
      write(*,'(/, A45, i3, A3, 1x, e17.10, ":"/)') 
     $   "Check orthogonality of Rnm, for lambda(", j,") =", lamb_lc
      call check_ortho ( lamb_lc )
!
      j = nmax
      n_param = j
      lamb_lc = anm(j) /( n_param - 0.5_wp)
      write(*,'(/, A45, i3, A3, 1x, e17.10, ":"/)') 
     $   "Check orthogonality of Rnm, for lambda(", j,") =", lamb_lc
      call check_ortho ( lamb_lc )
!
      end subroutine 
!----------------------------------------------------------------------
      subroutine entry_to_compare_diff_methods_for_dnm_ddnm
      implicit none 
!
      write(*,'(/,a,2x,a/)')
     $   "Check the different methods computing Dnm and Dnm':", 
     $   "(only for V=V_eh)"
!
      write(*,'(A, /, *(a7, 1x, a,/) )')
     $   'DENOTE FOR COMPARISON:',
     $   'Dnm1:', 'computed from Eq. (4) (for all V)',
     $   'dDnm1:', 'derivative of Dnm1',
     $   'Dnm2:', 'computed from Eq. (5) (definition; only for V=V_eh)',
     $   'dDnm2:', 'derivative of Dnm2',
     $   'Dnm3:', 'computed from Eq. (5) (simplified; only for V=V_eh)',
     $   'dDnm3:', 'derivative of Dnm3'
!
      write(*,'(/,A,/)') 
     $   "Calculating Dnm and Dnm' using Eq (5): (for only V=V_eh)"
!
      if ( allocated(dnm2) ) deallocate(dnm2) 
      allocate ( dnm2(nmax) )
      dnm2 = 0
!
      if ( allocated(ddnm2) ) deallocate(ddnm2) 
      allocate ( ddnm2(nmax) )
      ddnm2 = 0
!
      if ( allocated(dnm3) ) deallocate(dnm3) 
      allocate ( dnm3(nmax) )
      dnm3 = 0
!
      if ( allocated(ddnm3) ) deallocate(ddnm3) 
      allocate ( ddnm3(nmax) )
      ddnm3 = 0
!
      call evaltime ( 0, t1 )
      m_param = m_inp 
      do j = m_inp+1, nmax
         call calc_dnm_from_definition (
     $        m_param, j, dtx, dty, bnm(j:j), 
     $        dnm2(j:j), ddnm2(j:j) )
      enddo 
      call evaltime ( 1, t1 )
!
      call evaltime ( 0, t2 )
      m_param = m_inp 
      do j = m_inp+1, nmax
         call calc_dnm_from_definition_simplified (
     $        m_param, j, dtx, dty, bnm(j:j), 
     $        dnm3(j:j), ddnm3(j:j) )
      enddo 
      call evaltime ( 1, t2 )
!
      write(*,'("Dnm2, Elapsed Time:",1x,1pe12.5,1x,"(sec)",/)') t1
      write(*,'("Dnm3, Elapsed Time:",1x,1pe12.5,1x,"(sec)",/)') t2
!
      if ( allocated(dnm1) ) deallocate(dnm1) 
      allocate ( dnm1(nmax) )
      dnm1 = dnm
!
      if ( allocated(ddnm1) ) deallocate(ddnm1) 
      allocate ( ddnm1(nmax) )
      ddnm1 = ddnm
!
!     (5) vs (4):
      write(*,'(A, /, A5, 2A20, A20 )') 
     $   'Comparison:', 
     $   'j', 'Dnm1(j)', 'Dnm2(j)', 'Diff.'
!
      do j = m_inp+1, nmax
         write(*,'(i5, 2e20.10, 1e20.3)')
     $      j, dnm1(j), dnm2(j), abs(dnm1(j) - dnm2(j)) 
      enddo 
!
      write(*,'(A, /, A5, 2A20, A20 )') 
     $   'Comparison:', 
     $   'j', 'dDnm1(j)', 'dDnm2(j)', 'Diff.'
!
      do j = m_inp+1, nmax
         write(*,'(i5, 2e20.10, 1e20.3)')
     $   j, ddnm1(j), ddnm2(j), abs(ddnm1(j) - ddnm2(j)) 
      enddo 
!
      write(*,'(/,A50,1x, e10.3  )') 
     $  "Max |Dnm1  - Dnm2 | =", maxval( abs(dnm1 - dnm2) )
      write(*,'(  A50,1x, e10.3,/)') 
     $  "Max |dDnm1 - dDnm2| =", maxval( abs(ddnm1 - ddnm2) )
!
!     (5) simplified vs (4):
      write(*,'(A, /, A5, 2A20, A20 )') 
     $   'Comparison:', 
     $   'j', 'Dnm3(j)', 'Dnm2(j)', 'Diff.'
!
      do j = m_inp+1, nmax
         write(*,'(i5, 2e20.10, 1e20.3)')
     $      j, dnm3(j), dnm2(j), abs(dnm3(j) - dnm2(j)) 
      enddo 
!
      write(*,'(A, /, A5, 2A20, A20 )') 
     $   'Comparison:', 
     $   'j', 'dDnm3(j)', 'dDnm2(j)', 'Diff.'
!
      do j = m_inp+1, nmax
         write(*,'(i5, 2e20.10, 1e20.3)')
     $   j, ddnm3(j), ddnm2(j), abs(ddnm3(j) - ddnm2(j)) 
      enddo 
!
      write(*,'(/,A50,1x, e10.3 )') 
     $  "Max |Dnm3  - Dnm2 | =", maxval( abs(dnm3 - dnm2) )
      write(*,'(  A50,1x, e10.3,/)') 
     $  "Max |dDnm3 - dDnm2| =", maxval( abs(ddnm3 - ddnm2) )
      return 
      end subroutine 
!----------------------------------------------------------------------
!
!     r(t) = t**gam / ( 1 - t**gam ), r in (0,inf), t in (0,1), gam>1
!
      function r_func_wp ( gam, t )  result ( r )
      implicit none 
      real(wp), intent(in) :: gam, t
      real(wp) :: r
!
      r = t**gam / ( 1 - t**gam )
      return 
      end function
!-----
!
!     r'(t) = gam*t^(gam-1) / ( 1 - t**gam )^2, 
!
      function r1_func_wp ( gam, t )  result ( r )
      implicit none 
      real(wp), intent(in) :: gam, t
      real(wp) :: r
!
      r = gam*t**(gam-1) / (( 1 - t**gam )**2)
      return 
      end function
!----------------------------------------------------------------------
      subroutine read_arg
      implicit none 
      character(len=:),allocatable :: chval, chnam 
!!    character(len=1000) :: charg
      character(len=:),allocatable :: charg 
      logical :: found 
      integer :: j, k, nspace   
!
!
      allocate ( character(len=1000) :: charg )
!
!     First round:  
      n_inp = -1
      do j = 1,command_argument_count()
         call get_command_argument( j, charg )
         call lowercase ( charg ) 
         found = .false. 
         do k = 1, len_trim(charg) 
            if ( charg(k:k) .eq. '=' ) then 
               found = .true. 
               exit
            endif  
         enddo
         if ( found ) then 
            chnam = trim(adjustl(charg(:k-1)))
            chval = trim(adjustl(charg(k+1:)))
            select case( chnam ) 
            case('ivf')
               read(chval,*) ivf
               write(*,40) 'ivf =', ivf
            case('m')
               read(chval,*) m_inp 
               write(*,40) 'm =', m_inp 
               flag_m = .true.
            case('n')
               read(chval,*) n_inp
               write(*,40) 'n =', n_inp 
               flag_n = .true. 
            case('b') 
               call eval_num_of_spaces ( chval, nspace )
               nb = nspace + 1 
               if ( allocated(b_array) ) deallocate ( b_array )
               allocate ( b_array(nb) )
               read(chval,*) b_array
               if ( nb .eq. 1 ) then 
                  b = b_array(1)
                  write(*,50) 'b =', b
               else 
                  write(*,60) 'b ='
                  write(*,61)  b_array
               endif 
               flag_b = .true. 
            case('tol')
               read(chval,*) tol
               write(*,50) 'tol =', tol 
            case('pmax')
               read(chval,*) pmax
               write(*,40) 'pmax =', pmax 
            case('nlamb')
               read(chval,*) nlamb
               write(*,40) 'nlamb =', nlamb
            case('dlamb')
               read(chval,*) dlamb
               write(*,50) 'dlamb =', dlamb
            case('lamb1')
               read(chval,*) lamb1
               write(*,50) 'lamb1 =', lamb1
            case('lamb2')
               read(chval,*) lamb2
               write(*,50) 'lamb2 =', lamb2
            case('ioe')
               read(chval,*) ioe
               write(*,40) 'ioe =', ioe
            case('nmax')
               read(chval,*) nmax
               write(*,40) 'nmax =', nmax 
               flag_enm = .true. 
            case('dt')
               read(chval,*) dt
               write(*,50) 'dt =', dt
            case('gamt','gammat')
               read(chval,*) gamt 
               write(*,50) 'gamt =', gamt
            case('dtx')
               read(chval,*) dtx
               write(*,50) 'dtx =', dtx
            case('gamx','gammax')
               read(chval,*) gamx 
               write(*,50) 'gamx =', gamx
            case('dty')
               read(chval,*) dty
               write(*,50) 'dty =', dty 
            case('gamy','gammay')
               read(chval,*) gamy 
               write(*,50) 'gamy =', gamy
!
            case('reps1','eps1','epsilon1','epsilon_1')
               read(chval,*) reps1
               write(*,50) 'epsilon1 =', reps1
            case('reps2','eps2','epsilon2','epsilon_2')
               read(chval,*) reps2
               write(*,50) 'epsilon2 =', reps2
            case('epsilon', 'eps', 'reps')
               read(chval,*) reps
               write(*,50) 'epsilon =', reps 
            case('d', 'rd')
               read(chval,*) rd
               write(*,50) 'd =', rd 
            case('mu_r', 'rmur', 'mur')
               read(chval,*) rmur
               write(*,52) 'mu_r =', rmur, ' * m_0'
            case('r0', 'rr0')
               read(chval,*) rr0 
               write(*,50) 'r0 := epsilon*d/2', rr0 
!
            case('flag_write')
               read(chval,*) flag_write
               write(*,30) 'flag_write =', flag_write
            case('flag_dnm')
               read(chval,*) flag_dnm
               write(*,30) 'flag_dnm =', flag_dnm 
            case('flag_ortho')
               read(chval,*) flag_ortho
               write(*,30) 'flag_ortho =', flag_ortho 
            case('flag_fobj')
               read(chval,*) flag_fobj
               write(*,30) 'flag_fobj =', flag_fobj 
            case('flag_ord')
               read(chval,*) flag_ord 
               write(*,30) 'flag_ord =', flag_ord 
            case('flag_eq7')
               read(chval,*) flag_eq7 
               write(*,30) 'flag_eq7 =', flag_eq7 
!
            case('nsteps')
               read(chval,*) nsteps 
               flag_ord = .true.
               write(*,40) 'nsteps =', nsteps 
               write(*,30) 'flag_ord =', flag_ord 
            end select 
         else 
            cycle 
         endif 
      enddo
! 
      if ( n_inp .lt. 0 ) n_inp = m_inp + 1 
!
!     Second round: 
      do j = 1,command_argument_count()
         call get_command_argument( j, charg )
         call lowercase ( charg ) 
         found = .false. 
         do k = 1, len_trim(charg) 
            if ( charg(k:k) .eq. '=' ) then 
               found = .true. 
               exit
            endif  
         enddo
         if ( found ) then 
            chnam = trim(adjustl(charg(:k-1)))
            chval = trim(adjustl(charg(k+1:)))
            select case( chnam ) 
!
!        cname='mose2'  to define d=0.70 epsilon=16.8 mur=0.35
!             ='mos2'             d=0.65 epsilon=15.4 mur=0.275 
!             ='wse2'             d=0.70 epsilon=15.3 mur=0.2   
!             ='ws2'              d=0.70 epsilon=14.0 mur=0.175
!
            case('case','cname')
               cname = trim(adjustl(chval))
               write(*,20) 'case =', cname 
               select case ( cname )   
!     MoSe2:
!     ./a.exe m=0 nmax=11 d=0.7 epsilon=16.8 mur=0.35 
!     ./a.exe m=1 nmax=11 d=0.7 epsilon=16.8 mur=0.35
               case ('mose2')
                  rd   = 0.70_wp
                  reps = 16.8_wp
                  rmur = 0.35_wp 
!     MoS2:
!     ./a.exe m=0 nmax=11 d=0.65 epsilon=15.4 mur=0.275 
!     ./a.exe m=1 nmax=11 d=0.65 epsilon=15.4 mur=0.275 
               case ('mos2')
                  rd   = 0.65_wp
                  reps = 15.4_wp
                  rmur = 0.275_wp 
!
!     WSe2:
!     ./a.exe m=0 nmax=11 d=0.7 epsilon=15.3 mur=0.2   
!     ./a.exe m=1 nmax=11 d=0.7 epsilon=15.3 mur=0.2   
               case ( 'wse2' )
                  rd   = 0.70_wp
                  reps = 15.3_wp
                  rmur = 0.2_wp 
!
!     WS2:
!     ./a.exe m=0 nmax=11 d=0.7 epsilon=14.0 mur=0.175 
!     ./a.exe m=1 nmax=11 d=0.7 epsilon=14.0 mur=0.175 
               case ( 'ws2' )
                  rd   = 0.70_wp
                  reps = 14.0_wp
                  rmur = 0.175_wp 
               end select
!
               write(*,51) 'd =', rd
               write(*,51) 'epsilon =', reps 
               write(*,53) 'mu_r =', rmur, ' * m_0'
!
            end select 
         else 
            cycle 
         endif 
      enddo 
!
!     Correct ivf if necessary:
      if ( ivf .ne. 0 .and. ivf .ne. 1 ) ivf = 0
!
!     Determine delta_1, delta_2, and kappa:
      delta1 = ( reps - reps1 ) / ( reps + reps1 )
      delta2 = ( reps - reps2 ) / ( reps + reps2 )
      kappa  = (reps1 + reps2)/2
      write(*,51) 'delta1 =', delta1 
      write(*,51) 'delta2 =', delta2 
      write(*,51) 'kappa =', kappa 
!
      if ( allocated(chval) ) deallocate(chval)
      if ( allocated(chnam) ) deallocate(chnam)
      if ( allocated(charg) ) deallocate(charg)
      return 
 20   format( '*** Input: ', A20, x, A15  )
 30   format( '*** Input: ', A20, x, L15  )
 40   format( '*** Input: ', A20, x, i15  )
 50   format( '*** Input: ', A20, x, e15.7)
 51   format( '>>> Define ', A20, x, e15.7)
 52   format( '*** Input: ', A20, x, e15.7, a)
 53   format( '>>> Define ', A20, x, e15.7, a)
 60   format( '*** Input: ', A20 )
 61   format( 4x 5e15.7 )
      end subroutine 
!----------------------------------------------------------------------
      subroutine lowercase ( st ) 
      implicit none 
      character(len=*), intent(inout) :: st
!
!     LOCAL VARIABLES:
      integer i, k 
!
      do i = 1, len_trim(st)
         k = ichar( st(i:i) )
         if ( 64 .lt. k .and. k .lt. 91 ) 
     $      st(i:i) = achar( k + 32 )
      enddo
      return 
      end subroutine 
!----------------------------------------------------------------------
      subroutine usage 
      implicit none 
!
      write(*,'( * (A,/) )')
     $ 'Compile: gfortran -O3 main_varex.f  -o a.exe', 
     $ ' ',
     $ 'Example:',
     $ ' ',
     $ '   ./a.exe ivf=0 m=0 nmax=11 eps1=3.8 eps2=1.0' // 
     $     ' d=0.646 eps=16.8 mur=0.35',
     $ '   ',
     $ 'Herein ',
     $ '   ',
     $ '   ivf=0         define the potential function, e.g.:',  
     $ '                 + ivf=0: V=V_eh',
     $ '                 + ivf=1: V=V_RK',
     $ '   m=0           define the index m, e.g., m=0,1,2,...',
     $ '   nmax=11       define the max index of n, m+1<=n<=nmax',
     $ '   eps1=4.5      define dielectric constant epsilon_1=4.5',
     $ '   eps2=4.5      define dielectric constant epsilon_2=4.5',
     $ '   d=0.646       define thickness of semiconductor sheet',
     $ '   eps=16.8      define the dielectric constant epsilon=16.8',
     $ '   mur=0.35      define the exciton reduced mass mu_r=mur*m_0',
     $ '   flag_dnm=T    compare Dnm obtained from two methods',
     $ '   flag_ortho=T  check <Rnm Rnm> for various lambda values',
     $ '   flag_fobj=T   check <Rnm H_r Rnm> vs lambda, given m,n',
     $ '   flag_ord=T    check the accuracy of <Rnm H_r Rnm>',
     $ '   flag_eq7=T    verify Eq. (7) for |E_nm| = ... ?', 
     $ '   cname="mose2" or "mos2", "wse2", "ws2" some case names',
     $ '   ',
     $ 'MoSe2: cname="mose2"  <=> d=0.7 eps=16.8 mur=0.35',
     $ '   ./a.exe ivf=0 m=0 nmax=11 eps1=4.5 eps2=4.5 cname="mose2"',  
     $ '   ',
     $ 'MoS2: cname="mos2"    <=> d=0.65 eps=15.4 mur=0.275',
     $ '   ./a.exe ivf=0 m=0 nmax=11 eps1=4.5 eps2=4.5 cname="mos2"', 
     $ '   ',
     $ 'WSe2: cname="wse2"    <=> d=0.7 eps=15.3 mur=0.2',
     $ '   ./a.exe ivf=0 m=0 nmax=11 eps1=4.5 eps2=4.5 cname="wse2"',
     $ '   ',
     $ 'WS2: cname="ws2"      <=> d=0.7 eps=14.0 mur=0.175',
     $ '   ./a.exe ivf=0 m=0 nmax=11 eps1=4.5 eps2=4.5 cname="ws2"'  
! 
      end subroutine 
!----------------------------------------------------------------------
      subroutine eval_num_of_spaces ( ch, n )
      implicit none 
      character(len=*), intent(in) :: ch 
      integer, intent(out) :: n 
!
!     LOCAL VARIABLES:
      integer, parameter :: ispace = ichar(' ')
      logical :: flag 
      integer :: k 
!
      n = 0
      flag = .true. 
      do k = 1, len_trim(ch)
         if ( ichar(ch(k:k)) .eq. ispace ) then 
            if ( flag ) then 
               n = n + 1 
               flag = .false.
            endif 
         else 
            flag = .true. 
         endif 
      enddo 
      end subroutine
!----------------------------------------------------------------------
!
!     Parameters n and m are given in two cases: 
!        Given n=1,2,3,..., letting m=0,1,...,n-1    
!     such that m<=n-1, or n>=m+1. Or, 
!        Given m=0,1,..., letting n=m+1,m+2,...
!
!     R_{m,n} ( r ) 
!     = 
!        c_norm * 
!        r1**( m ) * 
!        exp( -r1 / 2 ) * 
!        L^{ 2*m }_{ n-m-1 } ( r1 )
!
!     where 
!     +  r1 = 2 * r / ( (n-1/2)*lambda ), 
!     +  r >= 0, 
!        lambda>0 is variational parameter (fitting parameter)
!     +  c_norm = sqrt( 2 * (n-m-1)! / (n+m-1)! ) /  
!                 ( lambda * (n-1/2)**(3/2) )
!        for m<=n-1, or n>=m+1.
!     +  L^{alpha}_{k} the associated Laguerre polynomial 
!
      function exciton_wave_r_nm ( m, n, lambda, r ) result ( v )
      implicit none 
      integer, intent(in)  :: m, n 
      real(wp), intent(in) :: lambda
      real(wp), dimension(:), intent(in) :: r 
      real(wp), dimension(size(r)) :: v
!
!     LOCAL VARIABLES:
      real(wp), dimension(:), allocatable :: 
     $   coef, r1, rnm  
      real(wp) :: a, c_norm, tmp  
      integer  :: nr, i 
!
!
!     Condition: m <= n-1
      if ( m .gt. n-1) return 
!
!
!***  To define a generalized Laguerre polynomial, or 
!     associated Laguerre polynomial:
!
!        L^{a}_{n} (x), for x:real, a:real, n>=0
!        =
!           sum_{i = 0}^{n} 
!              (-1)**i * C^{n+a}_{n-i} * x**i / (i!)
!        = sum_{i = 0}^{n} 
!              coef(i+1)               * x**i 
!
!     allocate ( coef(n+1) )
!     call laguerre_coef ( a, n, coef )
!
!
!     L^{ 2*m }_{ n-m-1 } ( r1 )
!
      allocate ( coef( (n-m-1) +1 ) )   
      coef = 0 
!
      a = m*2 
      call laguerre_coef ( a, n-m-1, coef )
!
      nr = size(r) 
!
      allocate ( r1(nr), rnm(nr) )
      do i = 1, nr 
         r1(i) = r(i) * 2 / ( (n - 0.5_wp)*lambda ) 
      enddo
!
!     L^{2*m}_{n-m-1} ( r1 ), for a=2*m:
      rnm = laguerre_eval_array ( 
     $      a, n-m-1, coef, nr, r1 )
!
!     
!     c_norm 
!     =  sqrt( 2 * (n-1-m)! / (n-1+m)! ) / ( lambda * (n - 1/2)**(3/2) )
!     =  sqrt( 2 * (n-1-m)! / [(n-1-m)! * (n-1-m+1) ... (n-1+m)] ) 
!        /  
!        ( lambda * (n - 1/2)**(3/2) )
!     =  sqrt( 2 /[(n-1-m+1) ... (n-1+m)] ) / ( lambda * (n - 1/2)**(3/2) )
!
      tmp = 2 
      do i = -m+1,m
         tmp = tmp / (n-1+i)
      enddo
      c_norm = sqrt( tmp ) / ( lambda * ( n-0.5_wp)**(1.5_wp) ) 
!
!     v = R_{n,m} (r):
!
      v = c_norm * exp(-r1/2) * rnm 
      if ( m .gt. 0 ) v = v * r1**m 
!
      deallocate ( coef, r1, rnm )
      return  
      end function
!-----
!
!     This is a tough part with heavy calculations. 
!
!     We calculate all these terms in only one subroutine
!
!     d0 = R_{m,n}   (r)
!     d1 = R_{m,n}'  (r)  [the 1st derivative of R_nm]
!     d2 = R_{m,n}'' (r)  [the 2nd derivative of R_nm]
!
!     R_{m,n} ( r ) 
!     =
!        Rnm (r1) 
!     =
!        c_norm * 
!        r1**( m ) * 
!        exp( -r1 / 2 ) * 
!        L^{ 2*m }_{ n-m-1 } ( r1 )
!  
!     where 
!        r1 = r * 2.0_wp / lambda / (n-0.5_wp)
!        [d/dr] r1 = 2.0_wp / lambda / (n-0.5_wp)
!        [d/dlambda] r1 = -r*2.0_wp / lambda**2 / (n-0.5_wp)
!
!     R_{m,n}' ( r ) 
!     = [d/dr1] Rnm( r1 ) * [d/dr] r1(r)
!     = Rnm'( r1 ) * r1'(r)
! 
!     R_{m,n}''( r ) 
!     = [d/dr] ( [d/dr1] Rnm( r1 ) * [d/dr] r1(r) )
!     = ([d/dr][d/dr1] Rnm(r1))*[d/dr]r1(r) + 
!           [d/dr1]Rnm(r1) * [d/dr][d/dr]r1(r)   
!     = [d^2/dr1^2] Rnm(r1) * ([d/dr]r1(r))^2 + 
!           [d/dr1]Rnm( r1 ) * [d^2/dr^2] r1(r)   
!     = [d^2/dr1^2] Rnm(r1) * ([d/dr]r1(r))^2 + 0
!     = [d^2/dr1^2] Rnm(r1) * r1'(r)**2 
!     = Rnm''(r1) * r1'(r)**2 
!
      subroutine calc_exciton_wave_r_nm ( 
     $           m, n, lambda, r, d0, d1, d2 ) 
      implicit none 
      integer, intent(in)  :: m, n 
      real(wp), intent(in) :: lambda
      real(wp), dimension(:), intent(in) :: r 
      real(wp), dimension(size(r)), intent(out) :: d0, d1, d2
!
!     size of d0, d1, d2 = size of r 
!
!     LOCAL VARIABLES:
      real(wp), dimension(:), allocatable :: 
     $   coef, r1, rnm, rnm_d1, rnm_d2 
      real(wp) :: a, c_norm, tmp, dr1_dr  
      integer  :: nr, i 
!
!
!     Condition: m <= n-1
      if ( m .gt. n-1 ) return 
!
      nr = size(r) 
!
!***  To define a generalized Laguerre polynomial, or 
!     associated Laguerre polynomial:
!
!        L^{a}_{n} (x), for x:real, a:real, n>=0
!        =
!           sum_{i = 0}^{n} 
!              (-1)**i * C^{n+a}_{n-i} * x**i / (i!)
!        = sum_{i = 0}^{n} 
!              coef(i+1)               * x**i 
!
!     allocate ( coef(n+1) )
!     call laguerre_coef ( a, n, coef )
!
!     L^{ 2*m }_{ n-m-1 } ( r1 )
!
      allocate ( coef( (n-m-1) +1 ) )   
      coef = 0 
!
      a = m*2 
      call laguerre_coef ( a, n-m-1, coef )
!
      allocate ( r1(nr), rnm(nr), rnm_d1(nr), rnm_d2(nr) )
      do i = 1, nr 
         r1(i) = r(i) * 2 / ( (n - 0.5_wp)*lambda ) 
      enddo
!
!     L^{2*m}_{n-m-1} ( r1 ), where a=2*m:
      rnm = laguerre_eval_array ( 
     $      a, n-m-1, coef, nr, r1 )
!
!     [d/dr1] L^{2*m}_{n-m-1} ( r1 ):
      rnm_d1 = laguerre_eval_array_d1 ( 
     $      a, n-m-1, coef, nr, r1 )
!
!     [d^2/dr1^2] L^{2*m}_{n-m-1} ( r1 ):
      rnm_d2 = laguerre_eval_array_d2 ( 
     $      a, n-m-1, coef, nr, r1 )
!
!     c_norm 
!     =  sqrt( 2 * (n-1-m)! / (n-1+m)! ) /  ( lambda * (n - 1/2)**(3/2) )
!     =  sqrt( 2 * (n-1-m)! / [(n-1-m)! * (n-1-m+1) ... (n-1+m)] ) 
!        /  
!        ( lambda * (n - 1/2)**(3/2) )
!     =  sqrt( 2 /[(n-1-m+1) ... (n-1+m)] ) / ( lambda * (n - 1/2)**(3/2) )
!
      tmp = 2 
      do i = -m+1,m
         tmp = tmp / (n-1+i)
      enddo
      c_norm = sqrt( tmp ) / ( lambda * ( n-0.5_wp)**(1.5_wp) ) 
!
!     So far,
!        rnm    = L^{2*m}_{n-m-1} ( r1 )
!        rnm_d1 = [d/dr1] L^{2*m}_{n-m-1} ( r1 )
!        rnm_d2 = [d^2/dr1^2] L^{2*m}_{n-m-1} ( r1 )
!
!     We ignore the normalizing coefficent, c_norm. We multiply it later.
!
!     d0 
!     = Rnm (r1) 
!     =
!        c_norm * 
!        r1**( m ) * 
!        exp( -r1 / 2 ) * L^{ 2*m }_{ n-m-1 } ( r1 )
!
!     --> d1=Rnm'(r1) and d2=Rnm''(r1) ? 
!
!!    We perform for m=0 first and correct all terms for m>0 later
!!    so we can use d0, d1 to calculate d2.
!!
!!    For m=0:  r1**m=1 
!
!     d0 
!     = exp(-r1/2) * L^{2*m}_{n-m-1} ( r1 )
      d0 = exp(-r1/2) * rnm 
!
!     R_{n,m}'(r) 
!     = [d/dr1] Rnm(r1) * [d/dr] r1 = d1 * r1'(r) 
!
!     Since 
!        r1 = r * 2.0_wp / lambda / (n-0.5_wp)
!     dr1/dr: 
      dr1_dr = 2.0_wp / lambda / (n-0.5_wp) 
!!
!!    For m=0:
!!
!!    d1 = [d/dr1] Rnm(r1)
!!    = [d/dr1] ( exp(-r1/2) * rnm )
!!    = ( exp(-r1/2)*rnm_d1 - 0.5_wp*exp(-r1/2)*rnm )  
!!    = exp(-r1/2)*( rnm_d1 - 0.5_wp*rnm )  
      d1 = exp(-r1/2)*( rnm_d1 - 0.5_wp*rnm ) 
!
!     R_{m,n}''( r ) 
!     = d/dr ( Rnm'( r1 ) * r1'(r) )
!     = d/dr ( Rnm'( r1 ) ) * r1'(r)   + Rnm'( r1 ) *d/dr (  r1'(r) )  
!     = Rnm''( r1 ) ) * (r1'(r))^2     + Rnm'( r1 ) * r1''(r)   
!     = Rnm''( r1 ) ) * (r1'(r))^2     + 0
!     = Rnm''( r1 ) ) * r1'(r) **2 
!     = d2            * r1'(r) **2 
!!
!!    For m=0:
!!
!!    d2 = Rnm''( r1 ) )
!!    =     
!        [d^2/dr1^2] ( exp(-r1/2) * rnm )
!!    =  
!!       [d/dr1] ( exp(-r1/2)*( rnm_d1 - 0.5_wp*rnm )  )
!!    = 
!!       -0.5_wp*exp(-r1/2)*( rnm_d1 - 0.5_wp*rnm ) 
!!       +  
!!       exp(-r1/2)*( rnm_d2 - 0.5_wp*rnm_d1 )
!!    = 
!!       exp(-r1/2)*
!!       (
!!          -0.5_wp*( rnm_d1 - 0.5_wp*rnm ) 
!!          +  
!!          ( rnm_d2 - 0.5_wp*rnm_d1 ) 
!!       ) 
!!    = 
!!       exp(-r1/2) *
!!       (
!!          -0.5_wp*rnm_d1 + 0.25_wp*rnm  
!!          +  
!!          rnm_d2 - 0.5_wp*rnm_d1  
!!       ) 
!!    = 
!!       exp(-r1/2) *
!!       (
!!          0.25_wp*rnm - rnm_d1  + rnm_d2 
!!       ) 
!!
      d2 = exp(-r1/2)*(  0.25_wp*rnm - rnm_d1 + rnm_d2 ) 
!
!     Correct m>0:
!
      if ( m .gt. 0 ) then 
!
!        d2 
!        = 
!        d^2/dr1^2
!        [
!           r1**m  * 
!           exp( -r1 / 2 ) * L^{ 2*m }_{ n-m-1 } ( r1 )
!        ]
!        (uv)'  = u'v + uv'    where v=r1**m, u=d0, u'=d1, u''=d2 
!        (uv)'' = (u'v + uv')'
!               = u''v + 2u'v' + uv''
         if ( m .gt. 2 ) then 
            d2 = d2 * r1**m + 2*d1* m*r1**(m-1) + d0 * m*(m-1)*r1**(m-2)
         else if ( m .eq. 2 ) then 
            d2 = d2 * r1**m + 2*d1* m*r1 + d0 * m       
         else ! m=1: 
            d2 = d2 * r1 + 2*d1
         endif
!
!        d1:
!        = 
!        d/dr1
!        [
!           r1**m  * 
!           exp( -r1 / 2 ) * L^{ 2*m }_{ n-m-1 } ( r1 )
!        ]
!        (uv)'  = u'v + uv'    where v=r1**m, u=d0, u'=d1, u''=d2 
         if ( m .gt. 1 ) then 
            d1 = d1 * r1**m + d0 * m*r1**(m-1) 
         else ! m=1: 
            d1 = d1 * r1 + d0 
         endif
!
!        d0:
!        = 
!        [
!           r1**m  * 
!           exp( -r1 / 2 ) * L^{ 2*m }_{ n-m-1 } ( r1 )
!        ]
         if ( m .gt. 1 ) then  
            d0 = d0 * r1**m 
         else 
            d0 = d0 * r1
         endif 
! 
      endif
!
!!    R_{m,n}''( r ) 
!!    = Rnm''(r1) * r1'(r)**2 
!!    = d2 * r1'**2 
      d2 = d2 * dr1_dr**2 
!
!!    R_{m,n}'( r ) 
!!    = Rnm'( r1 ) * r1'(r)
!!    = d1 * r1'
      d1 = d1 * dr1_dr  
!
!     Normalize:
      d0 = d0 * c_norm  
      d1 = d1 * c_norm  
      d2 = d2 * c_norm 
! 
      deallocate ( coef, r1, rnm, rnm_d1, rnm_d2 )
      return  
      end subroutine 
!----------------------------------------------------------------------
!
!     Generalized Laguerre polynomials, or 
!     Associated Laguerre polynomials
!        L^{a}_{n} (x), for x:real, a:real, n>=0
!     which are solutions of the differential equation
!        x*y'' + (a + 1 - x)*y' + n*y = 0 
!     As a=0, L^{a}_{n} becomes L_{n}, the standard Laguerre polynomial.
!
!        <u,v> = int_{0}^{inf} x**a * exp(-x) * u(r) * v(r) dr 
!        <L^{a}_{n}, L^{a}_{m}> = Gamma(n+a+1)/(n!) * delta_{m,n}
!
!     1. Definition in recurrence relation:
!
!        L^{a}_{0} (x) = 1
!        L^{a}_{1} (x) = 1 + a - x 
!        L^{a}_{k+1} (x) = [ (2*k + 1 + a - x)*L^{a}_{k}(x) - 
!                            (k + a)*L^{a}_{k-1}(x)           ] / (k+1)
!     for k=1,2,... 
!
!     2. Deffinition in the closed form (I use this one):
!
!        L^{a}_{n} (x) = sum_{i = 0}^{n} 
!                        (-1)**i * C^{n+a}_{n-i} * x**i / (i!)
!     where 
!        C^{a}_{k} 
!        = a! / [ k! * (a-k)! ] 
!        = Gamma(a+1) /[ Gamma(k+1) * Gamma(a-k+1) ]
!        = a*(a-1)*(a-2)*...*(a-k+1) / [ k*(k-1)*...2*1] 
!        = binom (a, k)
!
!     Ref.: 
!     +  https://en.wikipedia.org/wiki/Laguerre_polynomials
!
!----------------------------------------------------------------------
!
!     This source code is desined to be included inside a module.
!     It should work with different kinds of real number, e.g.:
!     wp = 4, 8, 16. 
!     while everything defined remains the same form. We do not have 
!     to modify anything, except the following:
!     +  include this file in a module, after "contains". 
!     +  assign the value of wp at the beginning to the module, 
!        as a global parameter, to define a real kind number.
!     +  set private for all subroutines inside 
!     +  make interface with new name for every subroutine which calls
!        that private subroutine.
!     Finally, make generic module to define generic interface for all 
!     the interface from everu module (with different kinds of number)
!     So, for wp = 4, 8, 16, we should have 3 (sub-)modules and 
!     1 generic module.
!
!     This idea also work with my Fortran MPFR library.
!
      subroutine laguerre_coef ( 
     $           a, n, coef )
      implicit none 
!!    integer, parameter :: wp = kind(1.0D0)   
!
!     for i = 0,n:
!        coef(i+1) = (-1)**i * C^{n+a}_{n-i} / (i!) 
!
!     L^{a}_{n} (x) = sum_{i = 0}^{n} 
!                     (-1)**i * C^{n+a}_{n-i} * x**i / (i!)
!                   = sum_{i = 0}^{n} 
!                     coef(i+1)               * x**i 
!
!     ARGUMENTS:
      real(kind=wp), intent(in) ::    
     $   a
      integer, intent(in) :: 
     $   n
      real(kind=wp), intent(out) ::
     $   coef(n+1)
!
!     DEPENDENCIES:
!!    real(kind=wp), external ::
!!   $   binom
!
!     LOCAL VARIABLES:
      integer    
     $   i
      real(kind=wp)
     $   ri  
!
!     EXECUTABLE STATEMENTS:
!  
      if      ( n .lt. 0 ) then 
         return 
      else if ( n .eq. 0 ) then 
         coef(1) = 1
      else if ( n .eq. 1 ) then 
         coef(1) = 1+a
         coef(2) = -1 
      else !  ( n >= 2 ) 
         i = 0
         coef(i+1) = binom( a+n, n-i )
         ri = 1 
         do i = 1, n
            ri = -ri / i
            coef(i+1) = binom( a+n, n-i ) * ri 
         enddo
      endif 
      return 
      end subroutine 
!-----
      function laguerre_eval_array ( 
     $         a, n, coef, m, x ) result ( f ) 
      implicit none 
!
!     ARGUMENTS:
      real(kind=wp), intent(in) ::    
     $   a
      integer, intent(in) :: 
     $   n, m 
      real(kind=wp), intent(in) ::
     $   coef(n+1), x(m) 
!
!     RETURN: 
      real(kind=wp)    
     $   f(m) 
!
!     LOCAL VARIABLES:
      integer    
     $   i
!
!     EXECUTABLE STATEMENTS:
!  
      if      ( n .lt. 0 ) then 
         f = 0
      else if ( n .eq. 0 ) then 
         f = 1
      else if ( n .eq. 1 ) then 
         f = 1+a - x 
      else !  ( n >= 2 )   
         f = coef(n+1)
         do i = n-1, 0, -1
            f = coef(i+1) + f*x 
         enddo
      endif 
      return 
      end function   
!-----
!
      function laguerre_eval_array_d1 ( 
     $         a, n, coef, m, x ) result ( f ) 
      implicit none 
!
!     ARGUMENTS:
      real(kind=wp), intent(in) ::    
     $   a
      integer, intent(in) :: 
     $   n, m
      real(kind=wp), intent(in) ::
     $   coef(n+1), x(m)
!
!     RETURN: 
      real(kind=wp)    
     $   f(m) 
!
!     LOCAL VARIABLES:
      integer    
     $   i
!
!     EXECUTABLE STATEMENTS:
!  
      if      ( n .lt. 0 ) then 
         f = 0
      else if ( n .eq. 0 ) then 
         f = 0
      else if ( n .eq. 1 ) then 
         f = -1 
      else !  ( n >= 2 )   
         f = coef(n+1) * n 
         do i = n-1, 1, -1
            f = i*coef(i+1) + f*x 
         enddo
      endif 
      return 
      end function   
!-----
!
      function laguerre_eval_array_d2 ( 
     $         a, n, coef, m, x ) result ( f ) 
      implicit none 
!!    integer, parameter :: wp = kind(1.0D0)   
!
!     ARGUMENTS:
      real(kind=wp), intent(in) ::    
     $   a
      integer, intent(in) :: 
     $   n, m
      real(kind=wp), intent(in) ::
     $   coef(n+1), x(m)
!
!     RETURN: 
      real(kind=wp)    
     $   f(m) 
!
!     LOCAL VARIABLES:
      integer    
     $   i
!
!     EXECUTABLE STATEMENTS:
!  
!!    if      ( n .lt. 0 ) then 
!!       f = 0
!!    else if ( n .eq. 0 ) then 
!!       f = 0
!!    else if ( n .eq. 1 ) then 
      if      ( n .lt. 2 ) then 
         f = 0 
      else !  ( n >= 2 )   
         f = coef(n+1) * n * (n-1) 
         do i = n-1, 2, -1
            f = i*(i-1)*coef(i+1) + f*x 
         enddo
      endif 
      return 
      end function   
!----------------------------------------------------------------------
      function binom ( a, k )  result ( c ) 
      implicit none 
!!    integer, parameter :: wp = kind(1.0D0)   
!
!     c = C^{a}_{k}  
!       = a! / [ k! * (a-k)! ] 
!       = Gamma(a+1) /[ Gamma(k+1) * Gamma(a-k+1) ]
!       = a*(a-1)*(a-1)*...*(a-k+1) / [ k*(k-1)*...2*1] 
!       = [(a-k-1)/1] * [(a-k-2)/2] * ... * [(a-k-k)/k] 
!
!     ARGUMENTS:
      real(kind=wp)   
     $   a
      integer
     $   k
!
!     RETURN: 
      real(kind=wp)   
     $   c
!
!     LOCAL VARIABLES:
      integer    
     $   i 
!
!     EXECUTABLE STATEMENTS:
!
!!    This will make the case a<=0 WRONG
!!    c = 0 
!!    if ( a.lt.0 .or. k.lt.0 .or. a.lt.k ) return 
      c = 1
      do i = 1, k
         c = c * (a-k+i) / i
      enddo
      return 
      end function 
!----------------------------------------------------------------------
      function f_quot ( m, n, lambda ) result ( f ) 
      implicit none 
      real(wp) :: f 
      integer, intent(in) :: m, n 
      real(wp), intent(in) :: lambda 
!
!     LOCAL VARIABLES:
      real(wp), dimension(:), allocatable ::
     $   d0, d1, d2
!
!
      allocate ( 
     $   d0(nt), d1(nt), d2(nt) ) 
!
!     here m is defined from the main program: 
      call calc_exciton_wave_r_nm ( 
     $     m, n, lambda, r, d0, d1, d2 ) 
!
!     f_quot ( n, lambda )  
!     =  
!        < R_{m,n} H_r R_{m,n} >
!     =
!        int_{0}^{inf} 
!           r * R_{m,n} ( r ) * 
!           H_r R_{m,n} ( r ) dr 
!     =
!        int_{0}^{1} 
!           [
!              -r(t)*R_{m,n}''(r(t)) - R_{m,n}'(r(t)) + 
!              r(t) * V(r(t)) * R_{m,n}(r(t))
!           ] *
!           R_{m,n} ( r(t) ) * 
!           r'(t)
!        dt
! 
      f = dot_product(
     $      -r*d2 - d1 + r*v*d0,  
     $      d0*r_prime  
     $   ) * dt
!
      f = f * alpha 
!
      deallocate ( d0, d1, d2  ) 
      return 
      end function 
!-----
      function f_obj ( lambda ) result ( f ) 
      implicit none 
      real(wp) :: f 
      real(wp), intent(in) :: lambda 
!
!     DEPENDENCIES: m_param, n_param
!
      f = f_quot ( m_param, n_param, lambda )
      return 
      end function 
!-----
!
!     We define the function 
!
!        f1_obj:  lambda |--> lambda*f_obj(lambda)
!
!     and compute its derivative (i.e., f1_obj'(lambda)) to obtain 
!
!        D_nm'(b) 
!     =
!        alpha / b / C1  +
!        4*d**2 / ( b**4 * C1 ) * 
!        ( 
!           [d/d lambda]( lambda * f_obj(lambda) ) / lambda  
!        )_{ 
!           lambda = 2*d/(n-1/2)/b 
!        }      
!
!     for any b>0, n >= m+1, m>=0.
!
      function f1_obj ( lambda ) result ( f ) 
      implicit none 
      real(wp) :: f 
      real(wp), intent(in) :: lambda 
!
      f = f_obj ( lambda ) * lambda 
      return 
      end function 
!-----
!
!   To search local minimum in [c,d] using Golden method.
!
!   Usage:
!       xopt = opti_golden_search ( f, c, d, eps )
!   where
!     +  f is f(x). We always assume that f(x) is unimodal in [c,d]. 
!        Otherwise, use opti_bracketing!
!     +  c,d is to define [c,d]
!     +  eps is absolute error
!
      subroutine opti_golden_search ( 
     $           c, d, eps, xs, fs )
      implicit none 
!
!     ARGUMENTS:
      real(wp) 
     $   c, d, eps, xs, fs 
!
!     LOCAL VARIABLES:
!     ga = inverse of the golden ratio, i.e. ( sqrt(5) + 1 )/2
!        = ( sqrt(5) - 1 )/2
!
      real(wp),parameter :: 
     $   ga = ( sqrt(5.0_wp) - 1.0_wp ) * 0.5_wp
      integer     
     $   j, jmax 
      real(wp)    
     $   a1, b1, l0, lj, x1, x2, f1, f2 
!
!
!     Note: 
!     + we always assume that f(x) is unimodal in [c,d].
!     + c .lt. d, and |c-d| should not be large. It's best to near 1.
!     + Check this codes with my lecture notes for every step.
!
!  1.
      a1 = c
      b1 = d
      l0 = d - c
      lj = l0 * ga 
! 
!  2.
!     Convergence criteria:
!     |b-a| * ga^Nmax <= eps -->  log(|b-a|) + Nmax*log(ga) = log(eps)
!
      jmax = int( ceiling( log( eps/abs(b1-a1) ) / log(ga) ) )
!
      do j = 2, jmax
!
         lj = lj*ga 
         x1 = a1 + lj
         x2 = b1 - lj
         f1 = f_obj (x1)
         f2 = f_obj (x2)
!
         if      ( f1 .lt. f2 ) then  
            b1 = x2
         else if ( f1 .gt. f2 ) then 
            a1 = x1
         else
            a1 = x1
            b1 = x2
         endif 
      enddo 
!
!  3.
      xs = ( a1 + b1 ) * 0.5_wp 
      fs = f_obj (xs)
      return 
      end subroutine 
!----------------------------------------------------------------------
      subroutine entry_to_define_grid 
      implicit none 
      integer  istat 
!
      nt = floor(1.0_wp / dt) - 1 
!
      write(unit=io0,fmt='(a,i8)') 
     $   'Allocating arrays for the grid with nt =', nt
!
      call clean_rtv_arrays 
!
      allocate ( 
     $   t(nt), r(nt), r_prime(nt), v(nt), 
     $   rw(nt), dw(nt), stat=istat ) 
!
      if ( istat .ne. 0 ) call abort 
!
      do k = 1, nt
         t(k) = k*dt 
      enddo
!
!     r(t):
      do k = 1, nt   
         r(k) = r_func_wp ( gamt, t(k) ) 
      enddo
!
!     r'(t):
      do k = 1, nt   
         r_prime(k) = r1_func_wp ( gamt, t(k) ) 
      enddo
!
      do k = 1, nt
         rw(k) = r_prime(k) * r(k)**3
      enddo
      return 
      end subroutine 
!----------------------------------------------------------------------
!
!     Co Cam problem with V_eh potential: ivf=0
!
      subroutine prob_cocam_setup_veh 
      implicit none 
!
      io0 = 6
!
      write(unit=io0,fmt='(/, 72("*"), /,a, *(/,3x,a) )') 
     $   'HNCam problem with V_eh potential function:', 
     $   "-alpha*[ (r*R')'/r - R*m^2/r^2 ] + V_eh(r)*R = E*R", 
     $   "<=>  alpha*[ -(r*R'(r))'/r + v(r)*R(r) ]     = E*R(r)", 
     $   "v(r) = V_eh(r)/alpha + m^2/r^2 ",
     $   "V_eh(r) = -C1*[ 1/sqrt(r^2+z0^2) +sum... +sum...],",
     $   "E and R = Energy and Wave function we want to calculate,",
     $   'C1 = e^2/(epsilon0*4*Pi * epsilon), C2 = m^2', 
     $   'alpha = hbar^2/(2*mu_r)', 
     $   ' ', 
     $   'SETTING PARAMETERS:'
!
!     here m is defined from the main program: 
      rm0 = m 
!
      write(unit=io0,fmt='(a)') 
     $   'Setting parameters and calculating v(x).'
!
      io0 = 6 
!
      rd1 = delta1
      rd2 = delta2 
      alpha = hbar2_over_2 / rmur
! 
!!    hbar2_over_2 = 38.09982112_wp = hbar^2 / 2 
!!    rmur = \mu_r 
!!
!!    -alpha*[ (1/r)*(r*R')' - (m^2/r^2)*R ] + V_eh(r)*R = lambda*R
!!    -(1/r)*(r*R')' + (m^2/r^2)*R + w0*V_eh(r)*R = w0*lambda*R
!!                     -------------------------- 
!!                                 V(r)        *R = w0*lambda*R
      w0 = 1.0_wp / alpha 
!
!!    -(1/r)*(r*R')' + V(r) * R                   = w0*lambda*R
!!    V(r) = m^2/r**2 + V_eh(r,0)
!!         = c2 /r**2 + c1*[ 1/sqrt(r^2+0^2) + sum... + sum... ]
!
      c1_org = -e2_over_eps0 / reps 
      c1 = c1_org 
!!
!!    resp = epsilon 
!!    e2_over_eps0 = 1439.9645468_wp  = e^2 / (epsilon_0 * 4 * pi)
!!    coef_r_kappa = e2_over_eps0**2 / ( 4*hbar2_over_2 )
!!    hbar2_over_2 = 38.09982112_wp = hbar^2 / (2 * m_e)
!!
!!    Divide both the sides of Hv = Ev by alpha = hbar**2/(2*mu_r)
      c1 = c1 / alpha
!!
!!    V_eh (r,z) 
!!    = [ -(e^2/eps0) / eps ] * 
!!      [ 1/sqrt(r^2 + z^2) + sum... + sum... ] 
!!    = c1 * 
!!      [ 1/sqrt(r^2 + z^2) + sum... + sum... ] 
!!    where 
!!    +  C1 = (e^2/(epsilon0*4*Pi)) = 1439.9645468   
!!    +  eps = reps = 15.3 
!!    +  z = 0 
!!    c2 = m^2 + dc2, where we set dc2<0 to test the fall-in-the-center case.
!!
      dc2 = 0 
      c2 = rm0**2 + dc2  
!
!!    V(r) = c2 /r**2 + V_eh(r)
!
      write(unit=io0,fmt='( *(a30, 2x, e14.7,/))') 
     $   'm =', rm0, 
     $   'alpha =', alpha,  
     $   'mur =', rmur, 
     $   '1/alpha =', 1.0_wp / alpha,
     $   'epsilon =', reps,  
     $   'epsilon_1 =', reps1, 
     $   'epsilon_2 =', reps2,
     $   'd =', rd,  
     $   'delta_1 =', delta1, 
     $   'delta_2 =', delta2, 
     $   'delta_1*delta_2 =', delta1*delta2,
     $   'C1 =', c1,  
     $   'C2 =', c2
!
      write(io0,'(/, "*** Calculating v(:) in HNCam problem.")')
      do k = 1, nt   
         v(k) = v_func_cocam_wp ( r(k) )
      enddo
!
      write(io0,'(a)') 'Done the calculation of v.' 
      write(io0,'(a, 1x, e14.7, ", ", e14.7, /)') 
     $   'v(1), v(nt) =', v(1), v(nt) 
      return 
      end subroutine 
!-----
      subroutine entry_to_clean_all_arrays 
      implicit none 
      if ( allocated(t)       ) deallocate( t )
      if ( allocated(r)       ) deallocate( r )
      if ( allocated(v)       ) deallocate( v )
      if ( allocated(rw)      ) deallocate( rw )
      if ( allocated(dw)      ) deallocate( dw )
      if ( allocated(r_prime) ) deallocate( r_prime )
      if ( allocated(dnm1)    ) deallocate( dnm1 )
      if ( allocated(ddnm1)   ) deallocate( ddnm1 )
      if ( allocated(dnm2)    ) deallocate( dnm2 )
      if ( allocated(ddnm2)   ) deallocate( ddnm2 )
      if ( allocated(dnm3)    ) deallocate( dnm3 )
      if ( allocated(ddnm3)   ) deallocate( ddnm3 )
      if ( allocated(nnm)     ) deallocate( nnm )
      if ( allocated(snm)     ) deallocate( snm )
      if ( allocated(dnm)     ) deallocate( dnm )
      if ( allocated(ddnm)    ) deallocate( ddnm )
      if ( allocated(anm)     ) deallocate( anm )
      if ( allocated(bnm)     ) deallocate( bnm )
      if ( allocated(cnm)     ) deallocate( cnm )
      if ( allocated(cnmd1)   ) deallocate( cnmd1 )
      if ( allocated(enm)     ) deallocate( enm )
      if ( allocated(rnm)     ) deallocate( rnm )
      if ( allocated(b_array) ) deallocate( b_array )
      if ( allocated(fq)      ) deallocate( fq )
      if ( allocated(lam_arr) ) deallocate( lam_arr )
      if ( allocated(m_arr)   ) deallocate( m_arr )
      if ( allocated(n_arr)   ) deallocate( n_arr )
      if ( allocated(fnam1)   ) deallocate( fnam1 )
      if ( allocated(fnam2)   ) deallocate( fnam2 )
      if ( allocated(cname)   ) deallocate( cname )
      if ( allocated(chtag)   ) deallocate( chtag )
      if ( allocated(fileout) ) deallocate( fileout )
      end subroutine
!-----
      subroutine clean_rtv_arrays 
      implicit none 
      if ( allocated(t)       ) deallocate( t )
      if ( allocated(r)       ) deallocate( r )
      if ( allocated(v)       ) deallocate( v )
      if ( allocated(rw)      ) deallocate( rw )
      if ( allocated(dw)      ) deallocate( dw )
      if ( allocated(r_prime) ) deallocate( r_prime )
      end subroutine 
!-----------------------------------------------------------------------
!  
!     Co Cam problem with V_RK potential: ivf=1
!
      subroutine prob_cocam_setup_vrk
      implicit none 
!
      io0 = 6 
!
      write(unit=io0,fmt='(/, 72("*"), /,a, *(/,3x,a) )') 
     $   'NGCam problem with V_RK potential function:', 
     $   "  -alpha*[ (r*R')'/r - R*m^2/r^2 ] + V_RK(r)*R = E*R",
     $   "Or,", 
     $   "   alpha*[ -(r*R'(r))'/r    +     v(r)*R(r) ]  = E*R(r)", 
     $   "where",
     $   "   v(r) = V_RK(r)/alpha + m^2/r^2 ",
     $   "        = c1*[ H0(kappa1*r) - Y0(kappa1*r) ] + c2/r^2",
     $   "E and R = Energy and Wave function we want to calculate,",
     $   "H0 and Y0 are the Struve and Bessel functions,",
     $   'c1 is constant, c2=m^2, alpha = hbar^2/(2*mu_r),', 
     $   'kappa1 = (epsilon_1 + epsilon_2)/(epsilon * d).', 
     $   ' ', 
     $   'SETTING PARAMETERS:'
!
!     here m is defined from the main program: 
      rm0 = m 
!
      write(unit=io0,fmt='(a)') 
     $   'Setting parameters and calculating v(x).'
!
      alpha = hbar2_over_2 / rmur 
!
!!    -alpha*[ (1/r)*(r*R')' - (m^2/r^2)*R ] + V_RK(r)*R = lambda*R
!!    -(1/r)*(r*R')' + (m^2/r^2)*R + w0*V_RK(r)*R = w0*lambda*R
!
      w0 = 1.0_wp / alpha 
!
!!    -(1/r)*(r*R')' + V(r) * R  = w0*lambda*R
!!    V(r) = m^2/r**2 + V_RK(r,0)
!!         = c2 /r**2 + ...
!
      if ( rr0 .lt. 0 ) rr0 = reps * rd /2 
!
!!    Reference:
!!       Giant Valley-Polarized Rydberg Excitons in Monolayer WSe2
!!       Revealed by Magneto-photocurrent Spectroscopy
!!    by Tianmeng Wang, Zhipeng Li, Yunmei Li, Zhengguang Lu, ...
!!    DOI: 10.1021/acs.nanolett.0c03167
!!    At p. 7639, 
!!       V_RK(r) = - e^2/(epsilon_0* 8*rr0) * [H0(kappa*r/rr0) - Y0(kappa*r/rr0)]
!!                 ------------------------
!!                 c1 
!!    where 
!!       kappa = (epsilon_1 + epsilon_2)/2
!!       rr0 = epsilon * d / 2 
!!
!!         1439.9645468
      c1 =-e2_over_eps0 * pi / ( 2*rr0 ) 
      c1 = c1 / alpha
!!
!!    Why? Since e2_over_eps0 == 1439.9645468_wp == e^2/(epsilon_0 * 4*pi),
!!    thus  
!!       c1 = pi * e^2/(epsilon_0 * 4*pi) / (2*rr0)
!!          = e^2/(epsilon_0 * 8*rr0), where rr0 = epsilon*d/2 
!!
!!    V_RK (r) 
!!    = -( 1439.9645468 / alpha) * pi / (reps * rd) * 
!        [
!           StruveH( 0, (reps1 + reps2) * r / ( reps * rd) )  -
!           BesselY( 0, (reps1 + reps2) * r / ( reps * rd) )  
!        ]
!!    = c1 * [
!           StruveH( 0, (reps1 + reps2) * r / ( reps * rd) )  -
!           BesselY( 0, (reps1 + reps2) * r / ( reps * rd) )  
!       ]
!     = c1 * [StruveH( 0, kappa1*r ) - BesselY( 0, kappa1*r )]
!
!     where 
!        (reps1 + reps2)/2 = kappa 
!        kappa1 = (reps1 + reps2) / ( reps * rd)
!
      kappa1 = (reps1 + reps2) / ( 2 * rr0 )
!
      dc2 = 0
      c2 = rm0**2 + dc2 
! 
!!    V(r) = m^2/r**2 + V_RK(r)
!!         = c2 /r**2 + V_RK(r)
!
      write(unit=io0,fmt='( *(a30, 2x, e14.7,/))') 
     $   'm =', rm0, 
     $   'alpha =', alpha,  
     $   'mur =', rmur, 
     $   '1/alpha =', 1.0_wp / alpha,
     $   'kappa1 =', kappa1,
     $   'epsilon =', reps,  
     $   'r0 := epsilon*d/2 =', rr0,  
     $   'epsilon_1 =', reps1, 
     $   'epsilon_2 =', reps2,
     $   'd =', rd,  
     $   'C1 =', c1,  
     $   'C2 =', c2  
!
      write(io0,'(/, "*** Calculating v(:) in HNCam problem.")')
      do k = 1, nt   
         v(k) = v_func_cocam_rkpotential_dp ( r(k) )
      enddo
!
      write(io0,'(a)') 'Done the calculation of v.' 
      write(io0,'(a, 1x, e14.7, ", ", e14.7, /)') 
     $   'v(1), v(nt) =', v(1), v(nt) 
      return
      end subroutine 
!-----------------------------------------------------------------------
      function v_func_cocam_wp (x)  result ( v )
      implicit none 
      real(wp), intent(in) :: x
      real(wp) :: v
!
!!    z0 = 1.0e-12_wp 
!!    z0 = 0 
!
      if ( c2 .eq. 0 ) then 
         v = c1*v_eh_sum_wp ( x, z0, rd1, rd2, rd )
         return 
      endif 
!
      if ( x .gt. 0.99_wp ) then 
         v = c1 * v_eh_sum_wp ( x, z0, rd1, rd2, rd ) + 
     $       c2 / x / x 
      else 
         v = ( (c1/c2)*x*v_eh_sum2_wp ( x, z0, rd1, rd2, rd ) + 
     $         1
     $       ) * c2 / x / x 
      endif 
      return 
      end function
!-----------------------------------------------------------------------
!
!     Potential force field from Co Cam study:      
!
!     v_eh_sum =
!        1/sqrt( r**2 + z**2 ) 
!        + 
!        sum_{p=0}^{inf} 
!           (delta1*delta2)**p * ( 
!              delta1/sqrt( r**2 + ((2*p+1)*d + z)**2 ) + 
!              delta2/sqrt( r**2 + ((2*p+1)*d - z)**2 ) 
!           )
!        +
!        sum_{p=1}^{inf} 
!           (delta1*delta2)**p * ( 
!              delta1/sqrt( r**2 + (2*p*d + z)**2 ) + 
!              delta2/sqrt( r**2 + (2*p*d - z)**2 ) 
!           )
!     for |z| <= d/2. 
!
!     Here, we should apply the intrinsic HYPOT function:
!
!        HYPOT(x,y) = sqrt( x**2 + y**2 ) 
!
!     It is the standard of Fortran 2008 and later.
!
!
      function v_eh_sum_wp ( 
     $         r, z, delta1, delta2, d )  result ( v ) 
      implicit none 
      real(wp) :: 
     $   v 
      real(wp), intent(in) :: 
     $   r, z, delta1, delta2, d
!
!     LOCAL VARIABLES:   
      real(wp), parameter :: 
     $   tole = epsilon(1.0_wp) * 2  
      integer 
     $   p, idelay 
      real(wp) 
     $   v0, v1, v2, d1d2, d1d2_pow_p, dv2  
!
!
      v0 = 1.0_wp / hypot( r, z )
!     
      p = 0 
      v1 = delta1 / hypot( r, (2*p+1)*d + z ) + 
     $     delta2 / hypot( r, (2*p+1)*d - z ) 
!
      d1d2  = delta1 * delta2
!
!     Make sure that |d1d2| .lt. 1.
!
      d1d2_pow_p = 1.0_wp 
!
      p = 1
      d1d2_pow_p = d1d2_pow_p * d1d2  
      v2 = d1d2_pow_p * ( 
     $      delta1 / hypot( r, (2*p+1)*d + z ) + 
     $      delta2 / hypot( r, (2*p+1)*d - z ) + 
     $      1.0_wp / hypot( r, (2*p  )*d + z ) + 
     $      1.0_wp / hypot( r, (2*p  )*d - z )  ) 
!
      idelay = 0 
      do
         p = p + 1 
         d1d2_pow_p = d1d2_pow_p * d1d2  
         dv2 = d1d2_pow_p * ( 
     $         delta1 / hypot( r, (2*p+1)*d + z ) + 
     $         delta2 / hypot( r, (2*p+1)*d - z ) + 
     $         1.0_wp / hypot( r, (2*p  )*d + z ) + 
     $         1.0_wp / hypot( r, (2*p  )*d - z )  ) 
         v2 = v2 + dv2 
         if ( abs(dv2) .le. tole * abs(v2) ) then 
            idelay = idelay + 1 
         else 
            idelay = 0 
         endif 
         if ( idelay .ge. 10 ) exit 
      enddo 
!
      v = v0 + v1 + v2 
      return 
      end function
!-----
!
!     v_eh_sum2 
!     = v_eh_sum * r
!     =   
!        1/sqrt( 1 + (z/r)**2 ) 
!        + 
!        r*(
!           sum_{p=0}^{inf} 
!           (delta1*delta2)**p * ( 
!              delta1/sqrt( r**2 + ((2*p+1)*d + z)**2 ) + 
!              delta2/sqrt( r**2 + ((2*p+1)*d - z)**2 ) 
!           )
!        +
!           sum_{p=1}^{inf} 
!           (delta1*delta2)**p * ( 
!              delta1/sqrt( r**2 + (2*p*d + z)**2 ) + 
!              delta2/sqrt( r**2 + (2*p*d - z)**2 ) 
!           )
!        )
!     for |z| <= d/2. 
!
!
      function v_eh_sum2_wp ( 
     $         r, z, delta1, delta2, d )  result ( v ) 
      implicit none 
      real(wp) :: 
     $   v 
      real(wp), intent(in) :: 
     $   r, z, delta1, delta2, d
!
!     LOCAL VARIABLES:   
      real(wp), parameter :: 
     $   tole = epsilon(1.0_wp) * 2   
      integer 
     $   p, idelay 
      real(wp) 
     $   v0, v1, v2, d1d2, d1d2_pow_p, dv2, r2, z2 
!
!
      r2 = r
      z2 = z 
!
      v0 = 1 / hypot( 1.0_wp, z2/r2 )
!     
      p = 0 
      v1 = delta1 / hypot( r2, (2*p+1)*d + z2 ) + 
     $     delta2 / hypot( r2, (2*p+1)*d - z2 ) 
!
      d1d2  = delta1 * delta2
!
!     Make sure that |d1d2| .lt. 1.
!
      d1d2_pow_p = 1 
!
      p = 1
      d1d2_pow_p = d1d2_pow_p * d1d2  
      v2 = d1d2_pow_p * ( 
     $      delta1 / hypot( r2, (2*p+1)*d + z2 ) + 
     $      delta2 / hypot( r2, (2*p+1)*d - z2 ) + 
     $           1 / hypot( r2, (2*p  )*d + z2 ) + 
     $           1 / hypot( r2, (2*p  )*d - z2 )  ) 
!
      idelay = 0 
      do
         p = p + 1 
         d1d2_pow_p = d1d2_pow_p * d1d2  
         dv2 = d1d2_pow_p * ( 
     $         delta1 / hypot( r2, (2*p+1)*d + z2 ) + 
     $         delta2 / hypot( r2, (2*p+1)*d - z2 ) + 
     $              1 / hypot( r2, (2*p  )*d + z2 ) + 
     $              1 / hypot( r2, (2*p  )*d - z2 )  ) 
         v2 = v2 + dv2 
         if ( abs(dv2) .le. tole * abs(v2) ) then 
            idelay = idelay + 1 
         else 
            idelay = 0 
         endif 
         if ( idelay .ge. 10 ) exit 
      enddo 
!
      v = v0 + r2*( v1 + v2 )
      return 
      end function
!----------------------------------------------------------------------
!
!!    V_RK (r,z) 
!!    = -( 1439.9645468 / alpha) * pi / (reps * rd) * 
!        [  StruveH( 0, (reps1 + reps2) * r / ( reps * rd) )  -
!           BesselY( 0, (reps1 + reps2) * r / ( reps * rd) )  ]
!     = c1 * [StruveH( 0, kappa1*r ) - BesselY( 0, kappa1*r )]
!     where 
!        (reps1 + reps2)/2 = kappa = 4.5 
!        reps = 15.3 
!        rd = 0.649
!        kappa1 = (reps1 + reps2) / ( reps * rd)
!
      function v_func_cocam_rkpotential_dp (x)  result ( v ) 
      implicit none 
      real(wp), intent(in) :: x
      real(wp) :: v
!!    real(dp), external :: struve_h0
      real(wp), intrinsic :: bessel_y0
      real(wp) :: x1, v1, v2, tol
!
!
      tol = 1.0e-12_dp 
      x1 = real( kappa1*x, kind=dp ) 
      v1 = c1 *(  real( struve_h0( x1, tol ), kind=wp ) - 
     $            bessel_y0(x1) 
     $         ) 
      v2 = c2 / x / x 
      v = v1 + v2 
      return 
      end function
!----------------------------------------------------------------------
!
!     Section to calculate the struve function numerically  
!     It works with double precision (real*8).
!
      function struve_h0 ( x, tol ) result ( h0 )
      implicit none 
!
!     ARGUMENTS: 
      real(wp), intent(in) :: x
      real(wp), intent(in), optional :: tol
      real(wp) :: h0
!  
!     LOCAL VARIABLES:
      real(wp), parameter :: 
     $   pi  = 3.14159265358979323846264338327950_wp,
     $   pih = pi / 2.0_wp, 
     $   pi2 = 2.0_wp / pi 
!
!     Variables for series
      real(wp) :: 
     $   term, x_half_sq, asymp_sum, diff, xa  
      integer :: m
!   
!     Variables for integration
      real(wp) :: 
     $   a, b, integral, local_tol
      integer :: nd
!
!
      local_tol = 1.0e-15_wp  
!
      if ( present(tol) ) then 
         if (0 .lt. tol .and. tol .lt. 1) local_tol = tol
      endif 
!
      xa = abs(x) 
!
      if (xa .lt. 5.0_wp) then
         h0 = 0.0_wp
         term = x * pi2
         x_half_sq = (x/2)**2
         m = 1
         do while ( abs(term) .gt. local_tol*abs(h0) )
            h0 = h0 + term
            term = term * (-x_half_sq)/(m+0.5_wp)/(m+0.5_wp)
            m = m + 1
            if (m .gt. 100) exit
         enddo
      else if ( 5.0_wp .le. xa .and. xa .lt. 30.0_wp ) then
         a = 0.0_wp
         b = pih
         nd = 0 
         integral = adaptive_simpson ( 
     $              x, a, b, local_tol, 
     $              integrand(x,a), integrand(x,b), 
     $              integrand( x, (a+b)/2 ), nd )
         h0 = integral * pi2 
      else
         asymp_sum = 0.0_wp
         term = 1.0_wp / x
         m = 0
         do while ( abs(term) .gt. local_tol*abs(asymp_sum) )
            asymp_sum = asymp_sum + term
            term = -term * ( (2*m + 1)/x )**2  
            m = m + 1
            if (m .gt. 10) exit 
         enddo
         diff = asymp_sum * pi2 
         h0 = bessel_y0(x) + diff
      endif
      return 
      end function struve_h0
!-----
!
!     Helper mathematical formula for the integrand
!
      function integrand (x, t) result (val)
      implicit none 
      real(wp), intent(in) :: x, t
      real(wp) :: val
!
      val = sin( x * cos(t) )
      return 
      end function integrand
!-----
!     Recursive Adaptive Simpson implementation
!
      recursive function adaptive_simpson ( 
     $      x, a, b, local_tol, fa, fb, fc, depth 
     $   ) 
     $   result(area)
      implicit none 
      real(wp), intent(in) :: 
     $   x, a, b, local_tol, fa, fb, fc
      integer, intent(in) :: 
     $   depth
!
!     LOCAL VARIABLES:
      real(wp) :: 
     $   area, c, h, d, e, fd, fe, s1, s2, error_est
!
!
      c = (a + b)/2
      h = b - a
      d = (a + c)/2
      e = (c + b)/2
!       
      fd = integrand(x,d)
      fe = integrand(x,e)
!
      s1 = (h/6) * (fa + 4*fc + fb)
      s2 = (h/12) * (fa + 4*fd + 2*fc + 4*fe + fb)
      error_est = (s2 - s1)/15
!
      if (abs(error_est) .le. local_tol .or. depth .gt. 30) then
         area = s2 + error_est
      else
         area = adaptive_simpson (
     $          x, a, c, local_tol/2, fa, fc, fd, depth+1 )  
     $          +
     $          adaptive_simpson (
     $          x, c, b, local_tol/2, fc, fb, fe, depth+1 )
      endif
      return 
      end function adaptive_simpson
!----------------------------------------------------------------------
!
!     To evaluate time elapsing between two marked points. 
!
!     call evaltime ( 0, dt )
!     <your process>
!     call evaltime ( 1, dt )
!
!     This returns the time elapsed to the variable dt as real*8.
!
      subroutine evaltime ( istat, dt )
      implicit none 
      integer     
     $   istat 
      real(8)     
     $   dt 
!
!     CALL SYSTEM_CLOCK ( [ COUNT, COUNT_RATE, COUNT_MAX ] )
!
!     For kind=4 arguments (and smaller integer kinds), COUNT 
!     represents milliseconds.
!     For kind=8 arguments (and larger integer kinds), COUNT 
!     typically represents micro- or nanoseconds depending on 
!     resolution of the underlying platform clock
!
      integer(8)  
     $   clock_rate, clock_max, t  
!
      if ( istat .eq. 0 ) then 
         call system_clock ( t, clock_rate, clock_max )
         dt = t 
      else 
         call system_clock ( t, clock_rate, clock_max )
         dt =  ( t - dt ) / clock_rate
      endif 
      return 
      end subroutine evaltime 
!----------------------------------------------------------------------
!
!     Approximate the derivative of a function FUNC at a point X by 
!     Ridders' method of polynomial extrapolation. 
!      + H   : input as an estimated initial stepsize; 
!              it need not be small, but rather should be an 
!              increment in x over which func changes substantially. 
!      ***     H must be nonzero in derivative. 
!      + ERR : an estimate of the error in the derivative
!
!     Modified by Tran Quoc Viet (viet204@gmail.com)
!
!=====
!     Original version: 
!        FUNCTION dfridr(func,x,h,err) 
!     obtained from 
!        NR in F77, F90, 5.7 Numerical Derivatives, p. 182-183
!
!     Ref.:
!        Ridders, C.J.F. 1982, 
!        Advances in Engineering Software, vol. 4, no. 2, pp. 75-76. [2]
!
!     Returns the derivative of a function func at a point x by 
!     Ridders' method of polynomial extrapolation. The value h 
!     is input as an estimated initial stepsize; it need not be small,
!     but rather should be an increment in x over which func changes
!     substantially. An estimate of the error in the derivative is 
!     returned as err. 
!     Parameters: Stepsize is decreased by CON at each iteration. Max size 
!     of tableau is set by NTAB. Return when error is SAFE worse than 
!     the best so far.
!
!     In dfridr, the number of evaluations of func is typically 6 to 12, 
!     but is allowed to be as great as 2xNTAB. As a function of input h, 
!     it is typical for the accuracy to get better as h is made larger, 
!     until a sudden point is reached where nonsensical extrapolation 
!     produces early return with a large error. You should therefore 
!     choose a fairly large value for h, but monitor the returned value err,
!     decreasing h if it is not small. For functions whose characteristic 
!     x scale is of order unity, we typically take h to be a few tenths.
!=====
!
      subroutine calc_deriv_ridder_wp (  
     $           func, x, h, df, report )
      implicit none 
      interface
         function func ( x )
         import :: wp
         implicit none
         real(wp), intent(in) :: x
         real(wp) :: func
         end function 
      end interface 
      real(wp), intent(in) ::
     $   x, h
      real(wp), intent(out) ::
     $   df 
      logical, intent(in), optional ::
     $   report  
!
!     LOCAL VARIABLES: 
      real(wp), parameter :: 
     $   con = 1.4_wp, con2 = con*con, 
     $   big = 1.e+30_wp, safe = 2.0_wp
      integer, parameter :: 
     $   ntab = 50
!!    real(wp), dimension(ntab,ntab) :: 
!!   $   a 
      real(wp), dimension(:,:), allocatable :: 
     $   a 
      integer 
     $   i, j
      real(wp) 
     $   err, errt, fac, hh
      logical :: 
     $   flag 
!
!     EXECUTABLE STATEMENTS:
!
      allocate ( a(ntab,ntab) ) 
!
      flag = .false.
      if ( present(report) ) flag = report
      err = big
      hh  = h
      a(1,1) = ( func(x+hh) - func(x-hh) )/( 2*hh )
      do i = 2, ntab
         hh = hh / con
         a(1,i) = ( func(x+hh) - func(x-hh) )/( 2*hh )
         fac = con2
         do j = 2, i
            a(j,i) = ( a(j-1,i)*fac - a(j-1,i-1) )/( fac - 1 )
            fac  = con2*fac
            errt = max( abs( a(j,i) - a(j-1,i)   ), 
     $                  abs( a(j,i) - a(j-1,i-1) ) )
            if ( errt .le. err ) then
               err = errt
               df  = a(j,i)
            endif
         enddo 
         if (  abs(a(i,i) - a(i-1,i-1)) .ge. err*safe ) exit 
      enddo
      if ( flag ) write(*,1) x, err
      deallocate ( a ) 
      return 
  1   format ( 
     $   '>>> At x0 =', 1pe15.7, 2x,         
     $   'Error estimate of df/dx =', 1pe15.7 )
      end subroutine 
!----------------------------------------------------------------------
!
!     Weakly orthonormality since lambda are varied 
!
      subroutine check_ortho ( lambda )
      implicit none 
      real(wp) 
     $   lambda, gtmp, htmp 
!
      gtmp = gamt
      htmp = dt
      call verify_ortho ( lambda, gtmp, htmp )
      return 
      end subroutine 
!-----
      subroutine verify_ortho ( lambda, gam, h )
      implicit none 
      real(wp), intent(in) :: 
     $   lambda, h, gam 
!
!     LOCAL VARIABLES:
      integer 
     $   nt, n1, n2 
      real(wp) 
     $   dt, tmp, err_ii, err_ij 
      real(wp), dimension(:), allocatable ::
     $   t, r, r_prime, v1r , v2r
!
!
      dt = h 
      nt = floor(1.0_wp / h) - 1 
      allocate( 
     $   t(nt), r(nt), r_prime(nt), v1r(nt), v2r(nt) )
      do k = 1, nt 
         t(k) = k*dt 
      enddo 
      do k = 1, nt   
         r(k) = r_func_wp ( gam, t(k) )
      enddo
      do k = 1, nt   
         r_prime(k) = r1_func_wp ( gamt, t(k) )
      enddo
!
!     <Rj, Rk> 
!     = int_{0}^{inf} r * Rj(r) * Rk(r) dr 
!     = int_{0}^{1} r(t) * Rj(r(t)) * Rk(r(r)) * r'(t) dt 
!     ~ dt * sum_{k=1}^{N}  r_k * Rj(r_k) * Rk(r_k) * r'_k  
!
      err_ii = -1 
      err_ij = -1 
!
      do n1 = m_param+1, nmax 
         v1r = exciton_wave_r_nm ( 
     $         m_param, n1, lambda, r ) 
         do n2 = m_param+1, nmax 
            v2r = exciton_wave_r_nm ( 
     $            m_param, n2, lambda, r ) 
            tmp = dot_product( v1r * r, v2r * r_prime ) * dt  
            write(*,fmt='(1pe9.1)',advance='no') tmp 
            if ( n1 .ne. n2 ) then 
               err_ij = max( err_ij, abs(tmp) )
            else 
               err_ii = max( err_ii, abs(tmp-1) )
            endif 
         enddo 
         write(*,*)
      enddo    
      write(*,'(/, 2( A25, 1x, e9.1, "," ) )') 
     $   'max |a_ii - 1| =', err_ii, 
     $   'max |a_ij - 0| =', err_ij 
      deallocate ( t, r, r_prime, v1r, v2r )
      return 
      end subroutine
!----------------------------------------------------------------------
!
!     D_{n,m} (b) 
!     = 
!        2 
!        sum_{p = 1}^{inf} 
!           ( delta1 * delta2 )**p * 
!           int_{0}^{inf} 
!              I_{n,m}(y) * exp(-2*p*b*y) 
!           dy 
!        +
!        (delta1 + delta2) *  
!        sum_{p = 0}^{inf} 
!           ( delta1 * delta2 )**p * 
!           int_{0}^{inf} 
!              I_{n,m}(y) * exp(-(2*p+1)*b*y) 
!           dy 
!
!     for every b>0, where  delta1, delta2 are in (0,1), 
!     and we put  
!
!     I_{n,m} (y)
!     = 
!        ( (n - 1 - m)! / (n - 1 + m)! ) * 
!        int_{0}^{inf}
!           J_{0}(y*x) * 
!           x**(2*m+1) * exp(-x) * ( L^{2*m}_{n-1-m} (x) )**2 
!        dx 
!
!
      subroutine calc_dnm_from_definition (
     $           m, n, dtx, dty, b_arr, dnm, ddnm )
      implicit none 
      integer, intent(in) :: m, n 
      real(wp), intent(in) :: dtx, dty
      real(wp), dimension(:), intent(in) :: b_arr
      real(wp), dimension(size(b_arr)) :: dnm, ddnm 
!
!     LOCAL VARIABLES:
      integer :: 
     $   nx, ny, io, k, p, nb, pmax
      real(wp), dimension(:), allocatable ::
     $   xt, tx, xt_prime, ty, yt, yt_prime, wsy, inm, 
     $   vx, lag_xt, lag_coef, vy, eyb1, eyb2, eyb2p 
      real(wp) ::
     $   b, del12, del12_p, coef_inm, stmp, 
     $   a2m, sdp, tol, dnm1
!
!
!     EXECUTABLE STATEMENTS
!
      io = 1 
      nb = size(b_arr) 
!!    gamx = 1.10_wp 
!!    gamy = 5.00_wp 
      b = 1.0e-3_wp 
      tol = 1.0e-12_wp  
      pmax = 500
!
      if ( n .lt. m+1 ) then 
         write(io,*) 
     %      'Cannot compute D_{n,m}(b) with n .lt. m+1 !'
         write(io,*) 
     $      'You must input n,m such that m>=0 and n >= m+1 !'
         return  
      endif 
!
      nx = floor(1.0_wp / dtx) 
      ny = floor(1.0_wp / dty)     
!
      write(io,41) 'm =', m, 'n =', n
      write(io,51) 'delta1 =', delta1, 'delta2 =', delta2
      write(io,51) 'gamx =', gamx, 'gamy =', gamy
      write(io,51) 'dtx =', dtx, 'dty =', dty
      write(io,41) 'nx =', nx, 'ny =', ny

 41   format( '*** Input: ', 2(A10, x, i15,   ',', 2x) )
 51   format( '*** Input: ', 2(A10, x, e15.7, ',', 2x) )
 62   format( '*** [', A13 ,'] = [', 1pE14.7, ',', 1pE14.7, ']' )
!
!
      allocate ( 
     $   xt(nx), tx(nx), xt_prime(nx), 
     $   yt(ny), ty(ny), yt_prime(ny), wsy(ny), 
     $   vx(nx), inm(ny), lag_xt(nx), 
     $   lag_coef((n-m-1) + 1), vy(ny), 
     $   eyb1(ny), eyb2(ny), eyb2p(ny) )   
!
!     tx:
      do k = 1, nx
         tx(k) = (k-1)*dtx 
      enddo
!
!     rx(t):
      do k = 1, nx   
         xt(k) = r_func_wp ( gamx, tx(k) ) 
      enddo
      write(io,62) 'xmin, xmax', xt(1), xt(nx)
!
!     rx'(t):
      do k = 1, nx   
         xt_prime(k) = r1_func_wp ( gamx, tx(k) ) 
      enddo
!
!     ty:
      do k = 1, ny
         ty(k) = (k-1)*dty 
      enddo
!
!     ry(t):
      do k = 1, ny   
         yt(k) = r_func_wp ( gamy, ty(k) ) 
      enddo
      write(io,62) 'ymin, ymax', yt(1), yt(ny)
!
!     ry'(t):
      do k = 1, ny   
         yt_prime(k) = r1_func_wp ( gamy, ty(k) ) 
      enddo
!
!
!***  To define a generalized Laguerre polynomial, or 
!     associated Laguerre polynomial:
!
!        L^{a}_{n} (x), for x:real, a:real, n>=0
!        =
!           sum_{i = 0}^{n} 
!              (-1)**i * C^{n+a}_{n-i} * x**i / (i!)
!        = sum_{i = 0}^{n} 
!              coef(i+1)               * x**i 
!
!     allocate ( coef(n+1) )
!     call laguerre_coef ( a, n, coef )
!
!
!     L^{ 2*m }_{ n-m-1 } ( xt )
!
      lag_coef = 0 
      a2m = m*2 
      call laguerre_coef ( a2m, n-m-1, lag_coef )
!
!     lag_xt(:) = L^{2*m}_{n-m-1} ( xt(:) ), where a2m=2*m:
      lag_xt = laguerre_eval_array ( 
     $         a2m, n-m-1, lag_coef, nx, xt )
!
!
!     For n >= m+1
!
!     coef_inm 
!     =  ( (n-1-m)! / (n-1+m)! )  
!     =  ( (n-1-m)! / (n-1-m)! / (n-1-m+1)/.../(n-1+m) )  
!     =  (                   1 / (n-1-m+1)/.../(n-1+m) )  
!
      coef_inm = 1 
      do k = -m+1,m
         coef_inm = coef_inm / (n-1+k)
      enddo
!
!     For k=1,ny:  let y = y(t(k)) = yt(k) 
!
!     I_{n,m} (yt(k)) 
!     = I_{n,m} (y)
!     = 
!        ( (n - 1 - m)! / (n - 1 + m)! ) * 
!        int_{0}^{inf}
!           J_{0}(y*x) * 
!           x**(2*m+1) * exp(-x) * ( L^{2*m}_{n-1-m} (x) )**2 
!        dx 
!     =
!        coef_inm *  
!        int_{0}^{1}
!           J_{0}(y*x(t)) * 
!           x(t)**(2*m+1) * exp(-x(t)) * 
!           ( L^{2*m}_{n-1-m} (x(t)) )**2 *
!           x'(t)
!        dt 
!     ~
!        coef_inm * 
!        sum_{ j = 1 }^{ nx }
!           bessel_j0 ( y*xt(j) ) * 
!           xt(j)**(2*m+1) * exp(-xt(j)) * 
!           lag_xt(j)**2 *
!           xt_prime(j) * 
!        dt
!     =
!        dot_product(  bessel_j0( y*xt ), vx )
!
!     where we calculate vec(:) before the loop of k=1,ny: 
!
!     vx(j)
!     =
!        coef_inm * 
!           xt(j)**(2*m+1) * exp(-xt(j)) * 
!           lag_xt(j)**2 *
!           xt_prime(j)  
!     for j=1,nx 
!
      vx =  coef_inm * 
     $      xt**(2*m+1) * exp(-xt) * 
     $      lag_xt**2 *
     $      xt_prime      
!
      do k = 1, ny 
         inm(k) = dot_product( bessel_j0( yt(k)*xt ), vx ) * dtx 
      enddo 
!
!     For every b>0, 
!
!     D_{n,m} (b) 
!     = 
!        2 
!        sum_{p = 1}^{inf} 
!           ( delta1 * delta2 )**p * 
!           int_{0}^{inf} 
!              I_{n,m}(y) * exp(-2*p*b*y) 
!           dy 
!        +
!        (delta1 + delta2) *  
!        sum_{p = 0}^{inf} 
!           ( delta1 * delta2 )**p * 
!           int_{0}^{inf} 
!              I_{n,m}(y) * exp(-(2*p+1)*b*y) 
!           dy 
!     = 
!        (delta1 + delta2) *  
!        int_{0}^{inf} 
!           I_{n,m}(y) * exp(-y*b) 
!        dy 
!        + 
!        sum_{p = 1}^{inf} 
!           2 * ( delta1 * delta2 )**p * 
!           int_{0}^{inf} 
!              I_{n,m}(y) * exp(-2*p*b*y) 
!           dy 
!        +
!        sum_{p = 1}^{inf} 
!           (delta1 + delta2) * ( delta1 * delta2 )**p * 
!           int_{0}^{inf} 
!              I_{n,m}(y) * exp(-(2*p+1)*b*y) 
!           dy 
!     = 
!        (delta1 + delta2) *  
!        int_{0}^{inf} 
!           I_{n,m}(y) * exp(-y*b) 
!        dy 
!        + 
!        sum_{p = 1}^{inf} 
!           ( delta1 * delta2 )**p * 
!           int_{0}^{inf} 
!              I_{n,m}(y) * ( 
!                    2 + (delta1 + delta2) * exp(-y*b) 
!              ) * 
!              exp(-2*p*b*y)   
!           dy 
!     = 
!        (delta1 + delta2) *  
!        int_{0}^{1} 
!           I_{n,m}(y(t)) * exp(-y(t)*b) * y'(t) 
!        dt 
!        + 
!        sum_{p = 1}^{inf} 
!           ( delta1 * delta2 )**p * 
!           int_{0}^{1} 
!              I_{n,m}(y(t)) * 
!              ( 
!                 2 + (delta1 + delta2) * exp(-y(t)*b) 
!              )* y'(t) * 
!              exp(-2*p*y(t)*b) 
!           dt 
!     ~ 
!        (delta1 + delta2) *  
!        sum_{j=1}^{ny} 
!           inm(j) * exp(-yt(j)*b) * yt_prime(j) *  
!           dt 
!        + 
!        sum_{p = 1}^{inf} 
!           ( delta1 * delta2 )**p * 
!           sum_{j=1}^{ny}
!              inm(j) * ( 
!                 2 + (delta1 + delta2) * exp(-yt(j)*b) 
!              )* yt_prime(j) * 
!              exp(-2*p*yt(j)*b) *  
!              dt 
!     ~ 
!        (delta1 + delta2)  *  
!        dot_product( inm * yt_prime, exp(-yt*b) ) * dt 
!        + 
!        sum_{p = 1}^{inf} 
!           ( delta1 * delta2 )**p * 
!           dot_product( vy, exp(-2*p*yt*b) ) * dt 
!
!     where we calculate vy(1:ny) in advance by  
!        vy
!        =
!        inm * yt_prime  *  
!        ( 2 + (delta1 + delta2) * exp(-yt*b)  )
!
!
      wsy = inm * yt_prime 
!
      if ( flag_write ) then 
         write(*,'(a)') 
     $   "Writing k, t(k), y(k), I_nm(k), I_nm(k)*y'(k) "//
     $   "to tmp_k_t_yt_inm_inm-mul-yprime_def.txt"
         open ( 
     $      newunit=io, 
     $      file='tmp_k_t_yt_inm_inm-mul-yprime_def.txt', 
     $      action='write' )
         write(io,'( "#", a4,  4(1x,a16) )') 
     $      'k', 't(k)', 'y(k)', 'I_nm(k)', "I_nm(k)*y'(k)"
         do k = 1, ny 
            write(io,'( i5, 4(1x,e16.7e3) )') 
     $      k, ty(k), yt(k), inm(k), wsy(k)
         enddo
         close(io)
      endif 
!
!***  Calculating D_{n,m}(b):
!
      do k = 1, nb
!
         b = b_arr(k)
!
!        Method from Eqs. (5)(6):
!
         eyb1 = exp(-yt*b)
         eyb2 = eyb1 * eyb1
!
!        int_{0}^{inf} I_{n,m}(y) * exp(-b*y) dy:
         stmp = dot_product( wsy, eyb1 ) * dty
!
         dnm1 = stmp * (delta1 + delta2) 
!
!        I_{n,m}(y) * [ 2 + (delta1 + delta2)*exp(-b*y)] = 
         vy =
     $      wsy *   
     $      ( 2 + (delta1 + delta2) * eyb1 )
!
!        dnm1 = dnm1 + 
!           sum_{p=1}^{inf} 
!           (delta1*delta2)**p * 
!           int_{0}^{inf}
!              I_{n,m}(y) * [ 2 + (delta1 + delta2)*exp(-b*y) ] * exp(-2*p*y) 
!           dy 
!
         eyb2p = 1.0_wp  
         del12 = delta1 * delta2
         del12_p = 1
         p = 0
         do 
            p = p + 1 
            del12_p = del12_p * del12 
            eyb2p = eyb2p * eyb2  
!
!!          int_{0}^{inf}
!!             I_{n,m}(y) * [ 2 + (delta1 + delta2)*exp(-b*y) ] * exp(-2*p*y) 
!!          dy  
            stmp = dot_product ( vy, eyb2p ) * dty
!
            sdp = del12_p * stmp
!
            dnm1 = dnm1 + sdp 
            if ( abs(sdp) .le. tol*abs(dnm1) ) exit  
            if ( p .gt. pmax ) then 
               write(io,*) 'warning: p .gt. pmax' 
               exit
            endif  
         enddo 
         dnm(k) = dnm1 
      enddo 
!
!***  Calculating D_{n,m}'(b):
!
      wsy = wsy * yt
!
      do k = 1, nb
!
         b = b_arr(k)
!
!        Method from Eqs. (5)(6):
!
         eyb1 = exp(-yt*b)
         eyb2 = eyb1 * eyb1
!
!        int_{0}^{inf}  y * I_{n,m}(y) * exp(-b*y) dy:
         stmp = dot_product( wsy, eyb1 ) * dty
!
         dnm1 = stmp * (delta1 + delta2) 
!
!        (delta1 + delta2)*exp(-b*y): 
         vy = (delta1 + delta2) * eyb1 
!
!        dnm1 = dnm1 + 
!           sum_{p=1}^{inf} 
!           (delta1*delta2)**p * 
!           int_{0}^{inf}
!              y*I_{n,m}(y)*[4*p+(1+2*p)*(delta1+delta2)*exp(-b*y)]* exp(-2*p*y) 
!           dy 
!
         eyb2p = 1.0_wp  
         del12 = delta1 * delta2
         del12_p = 1
         p = 0
         do 
            p = p + 1 
            del12_p = del12_p * del12 
            eyb2p = eyb2p * eyb2  
!
!!          int_{0}^{inf}
!!             y*I_{n,m}(y) * [ 4*p + (1+2*p)*(delta1+delta2)*exp(-b*y) ]* exp(-2*p*y) 
!!          dy 
            stmp = dot_product ( 
     $             wsy * ( 4*p + (1+2*p)*vy ), 
     $             eyb2p ) * dty
!
            sdp = del12_p * stmp
!
            dnm1 = dnm1 + sdp 
            if ( abs(sdp) .le. tol*abs(dnm1) ) exit  
            if ( p .gt. pmax ) then 
               write(io,*) 'warning: p .gt. pmax' 
               exit
            endif  
         enddo 
         ddnm(k) = -dnm1 
      enddo
      deallocate (
     $   xt, tx, xt_prime, ty, yt, yt_prime, wsy, inm, 
     $   vx, lag_xt, lag_coef, vy, eyb1, eyb2, eyb2p ) 
      return 
      end subroutine 
!----------------------------------------------------------------------
!
!     D_{n,m} (b) 
!     = 
!        int_{0}^{inf} 
!        I_{n,m}(y) * 
!        ( 
!           (delta1 + delta2) * exp(-b*y) + 
!           2 * delta1 * exp(-2*b*y) 
!        )/(
!           1 - delta1 * delta2 * exp(-2*b*y) 
!        ) 
!        dy 
!
!     D_{n,m}' (b) 
!     = 
!        int_{0}^{inf} 
!        I_{n,m}(y) * y * exp(-b*y) *  
!        ( 
!           (delta1 + delta2) * delta1 * delta2 * exp(-2*b*y) + 
!           (delta1 + delta2) + 
!           4 * delta1 * delta2 * exp(-*b*y) 
!        )/(
!           ( 1 - delta1 * delta2 * exp(-2*b*y) )**2 
!        ) 
!        dy 
!
!     for every b>0, where  delta1, delta2 are in (0,1), 
!
!     I_{n,m} (y)
!     = 
!        ( (n - 1 - m)! / (n - 1 + m)! ) * 
!        int_{0}^{inf}
!           J_{0}(y*x) * 
!           x**(2*m+1) * exp(-x) * ( L^{2*m}_{n-1-m} (x) )**2 
!        dx 
!
      subroutine calc_dnm_from_definition_simplified (
     $            m, n, dtx, dty, b_arr, dnm, ddnm )
      implicit none 
      integer, intent(in) :: m, n 
      real(wp), intent(in) :: dtx, dty
      real(wp), dimension(:), intent(in) :: b_arr
      real(wp), dimension(size(b_arr)) :: dnm, ddnm 
!
!     LOCAL VARIABLES:
      integer :: 
     $   nx, ny, io, k, nb
      real(wp), dimension(:), allocatable ::
     $   xt, tx, xt_prime, ty, yt, yt_prime, wsy, inm, vx, 
     $   lag_xt, lag_coef, eyb1, eyb2, wsy_yt, eyb2_d1d2  
      real(wp) ::
     $   b, coef_inm, a2m
!
!     EXECUTABLE STATEMENTS:
!
      io = 1 
      nb = size(b_arr) 
      b = 1.0e-3_wp 
!
      if ( n .lt. m+1 ) then 
         write(io,*) 
     $      'Cannot compute D_{n,m}(b) with n .lt. m+1 !'
         write(io,*) 
     $      'You must input n,m such that m>=0 and n >= m+1 !'
         return  
      endif 
!
      nx = floor(1.0_wp / dtx) 
      ny = floor(1.0_wp / dty)     
!
      write(io,41) 'm =', m, 'n =', n
      write(io,51) 'delta1 =', delta1, 'delta2 =', delta2
      write(io,51) 'gamx =', gamx, 'gamy =', gamy
      write(io,51) 'dtx =', dtx, 'dty =', dty
      write(io,41) 'nx =', nx, 'ny =', ny

 41   format( '*** Input: ', 2(A10, x, i15,   ',', 2x) )
 51   format( '*** Input: ', 2(A10, x, e15.7, ',', 2x) )
 62   format( '*** [', A13 ,'] = [', 1pE14.7, ',', 1pE14.7, ']' )
!
!
      allocate ( 
     $   xt(nx), tx(nx), xt_prime(nx), 
     $   yt(ny), ty(ny), yt_prime(ny),
     $   vx(nx), inm(ny), lag_xt(nx), 
     $   wsy(ny), wsy_yt(ny), lag_coef((n-m-1)+1),  
     $   eyb1(ny), eyb2(ny), eyb2_d1d2(ny) )   
!
!     tx:
      do k = 1, nx
         tx(k) = (k-1)*dtx 
      enddo
!
!     rx(t):
      do k = 1, nx   
         xt(k) = r_func_wp ( gamx, tx(k) ) 
      enddo
      write(io,62) 'xmin, xmax', xt(1), xt(nx)
!
!     rx'(t):
      do k = 1, nx   
         xt_prime(k) = r1_func_wp ( gamx, tx(k) ) 
      enddo
!
!     ty:
      do k = 1, ny
         ty(k) = (k-1)*dty 
      enddo
!
!     ry(t):
      do k = 1, ny   
         yt(k) = r_func_wp ( gamy, ty(k) ) 
      enddo
      write(io,62) 'ymin, ymax', yt(1), yt(ny)
!
!     ry'(t):
      do k = 1, ny   
         yt_prime(k) = r1_func_wp ( gamy, ty(k) ) 
      enddo
!
!
!***  To define a generalized Laguerre polynomial, or 
!     associated Laguerre polynomial:
!
!        L^{a}_{n} (x), for x:real, a:real, n>=0
!        =
!           sum_{i = 0}^{n} 
!              (-1)**i * C^{n+a}_{n-i} * x**i / (i!)
!        = sum_{i = 0}^{n} 
!              coef(i+1)               * x**i 
!
!     allocate ( coef(n+1) )
!     call laguerre_coef ( a, n, coef )
!
!
!     L^{ 2*m }_{ n-m-1 } ( xt )
!
      lag_coef = 0 
      a2m = m*2 
      call laguerre_coef ( a2m, n-m-1, lag_coef )
!
!     lag_xt(:) = L^{2*m}_{n-m-1} ( xt(:) ), where a2m=2*m:
      lag_xt = laguerre_eval_array ( 
     $         a2m, n-m-1, lag_coef, nx, xt )
!
!
!     For n >= m+1
!
!     coef_inm 
!     =  ( (n-1-m)! / (n-1+m)! )  
!     =  ( (n-1-m)! / (n-1-m)! / (n-1-m+1)/.../(n-1+m) )  
!     =  (                   1 / (n-1-m+1)/.../(n-1+m) )  
!
      coef_inm = 1 
      do k = -m+1,m
         coef_inm = coef_inm / (n-1+k)
      enddo
!
!     For k=1,ny:  let y = y(t(k)) = yt(k) 
!
!        I_{n,m} ( y(k) ) 
!     = 
!        ( (n - 1 - m)! / (n - 1 + m)! ) * 
!        int_{0}^{inf}
!           J_{0}( y(k) * x ) * 
!           x**(2*m+1) * exp(-x) * ( L^{2*m}_{n-1-m} (x) )**2 
!        dx 
!     =
!        coef_inm *  
!        int_{0}^{1}
!           J_{0} ( y(k) * x(t) ) * 
!           x(t)**(2*m+1) * exp(-x(t)) * 
!           ( L^{2*m}_{n-1-m} (x(t)) )**2 *
!           x'(t)
!        dt 
!     ~
!        coef_inm * 
!        sum_{ j = 1 }^{ nx }
!           bessel_j0 ( y(k) * xt(j) ) * 
!           xt(j)**(2*m+1) * exp(-xt(j)) * 
!           lag_xt(j)**2 *
!           xt_prime(j) * 
!        dt
!     =
!        dot_product(  bessel_j0( y(k) * xt ), vx )
!
!     where we calculate vec(:) before the loop of k=1,ny: 
!
!        vx (j)
!     =
!        coef_inm * 
!           xt(j)**(2*m+1) * exp(-xt(j)) * 
!           lag_xt(j)**2 *
!           xt_prime(j)  
!     for j=1,nx 
!
!     vx( x(j) ):
      vx =  coef_inm * 
     $      xt**(2*m+1) * exp(-xt) * 
     $      lag_xt**2 *
     $      xt_prime      
!
!     I_{n,m} ( y(k) ) = inm(k):
      do k = 1, ny 
         inm(k) = dot_product( bessel_j0( yt(k)*xt ), vx ) * dtx 
      enddo 
!
!     wsy(k) = inm(k) * y'( t(k) )
      wsy = inm * yt_prime 
!
!     wsy_yt = inm * yt_prime * yt
      wsy_yt = wsy            * yt
!
      if ( flag_write ) then 
         write(*,'(a)') 
     $   "Writing k, t(k), y(k), I_nm(k), I_nm(k)*y'(k) "//
     $   "to tmp_k_t_yt_inm_inm-mul-yprime_def_sim.txt"
         open ( 
     $      newunit=io, 
     $      file='tmp_k_t_yt_inm_inm-mul-yprime_def_sim.txt', 
     $      action='write' )
         write(io,'( "#", a4,  4(1x,a16) )') 
     $      'k', 't(k)', 'y(k)', 'I_nm(k)', "I_nm(k)*y'(k)"
         do k = 1, ny 
            write(io,'( i5, 4(1x,e16.7e3) )') 
     $      k, ty(k), yt(k), inm(k), wsy(k)
         enddo
         close(io)
      endif 
!
!***  Calculating D_{n,m}(b):
!
      do k = 1, nb
!
         b = b_arr(k)
!
!     D_{n,m} (b) 
!     = 
!        int_{0}^{inf} 
!        I_{n,m}(y) * 
!        ( 
!           (delta1 + delta2) * exp(-b*y) + 
!           2 * delta1 * delta2 * exp(-2*b*y) 
!        )/(
!           1 - delta1 * delta2 * exp(-2*b*y) 
!        ) 
!        dy 
!
         eyb1 = exp(-yt*b)
         eyb2 = eyb1 * eyb1
!
         eyb2_d1d2 = delta1 * delta2 * eyb2  
!
         dnm(k) = dot_product( 
     $      ( 
     $         (delta1 + delta2) * eyb1 + 
     $         2 * eyb2_d1d2
     $      )/(
     $         1 - eyb2_d1d2
     $      ),  
     $      wsy 
     $   ) * dty  
!
!***  Calculating D_{n,m}'(b):
!
!     D_{n,m}' (b) 
!     = 
!        int_{0}^{inf} 
!        I_{n,m}(y) * y * exp(-b*y) *  
!        ( 
!           (delta1 + delta2) * delta1 * delta2 * exp(-2*b*y) + 
!           (delta1 + delta2) + 
!           4 * delta1 * delta2 * exp(-*b*y) 
!        )/(
!           ( 1 - delta1 * delta2 * exp(-2*b*y) )**2 
!        ) 
!        dy 
!
         ddnm(k) = -dot_product(
     $      eyb1 *  
     $      ( 
     $         (delta1 + delta2) * eyb2_d1d2 + 
     $         (delta1 + delta2) + 
     $         4 * delta1 * delta2 * eyb1  
     $      )/(
     $         ( 1 - eyb2_d1d2 )**2 
     $      ), 
     $      wsy_yt 
     $   ) * dty  
!
      enddo
!
      deallocate (
     $   xt, tx, xt_prime, ty, yt, yt_prime, wsy, wsy_yt, inm, 
     $   vx, lag_xt, lag_coef, eyb1, eyb2, eyb2_d1d2 ) 
      return 
      end subroutine 
!----------------------------------------------------------------------
!
!     For n >= m+1, m>=0, 
!        b = bnm(j) = 2 * rd / anm(j),
!     we compute 
!        D_nm(b) 
!     =
!        alpha / C1 / lambda  - 1 - 
!        4*d**2 / ( b**2 * C1 * lambda ) * 
!        ( 
!           f_obj(lambda) 
!        )_{ 
!           lambda = 2*d/(n-1/2)/b 
!        }      
!     Put 
!        f1_obj(lambda) = lambda*f_obj(lambda)
!     We compute
!        D_nm'(b) 
!     =
!        ( (n-1/2) / d / C1 ) * 
!        ( 
!           alpha 
!           +
!           4*d**2 / (b**2) * 
!           f1_obj ' (lambda)
!        )_{ 
!           lambda = 2*d/(n-1/2)/b 
!        }      
!
      subroutine calc_dnm_eq4 (  
     $           m, n, barr, dnm, ddnm )
      implicit none 
      integer, intent(in) :: m, n 
      real(wp), dimension(:), intent(in) :: barr
      real(wp), dimension(size(barr)) :: dnm, ddnm
!
!     LOCAL VARIABLES:
      integer 
     $   k, nb 
      real(wp)
     $   b, lambn, dlamb, flamb, df1, alfa, cc1   
      logical 
     $   flag 
!
!     EXECUTABLE STATEMENTS:
!
      nb = size(barr)
      m_param = m
      n_param = n 
      cc1  = e2_over_eps0 / reps 
      alfa = hbar2_over_2 / rmur 
      dlamb = 1.0e-2_wp
      flag = .false. 
      do k = 1, nb
         b = barr(k) 
         lambn = 2*rd / b / (n - 0.5_wp)
         flamb = f_obj ( lambn )
         dnm(k) = alfa/cc1/lambn - 1 - 
     $            flamb * 4*rd**2 / (b**2 * cc1 * lambn) 
         call calc_deriv_ridder_wp (  
     $        f1_obj, lambn, dlamb, df1, flag )
         ddnm(k) = (
     $               alfa + df1*4*rd**2/(b**2)  
     $             )*(n - 0.5_wp) / (2 * rd * cc1) 
      enddo 
      return 
      end subroutine 
!----------------------------------------------------------------------
      subroutine check_conv_of_f_quot ( 
     $           m_arr, n_arr, dt0, nsteps, lamb, f )
      implicit none 
      integer, dimension(:), intent(in) :: 
     $   m_arr, n_arr
      integer, intent(in) :: 
     $   nsteps  
      real(wp), intent(in) :: 
     $   dt0 
      real(wp), dimension(size(n_arr)), intent(in) :: 
     $   lamb
      real(wp), dimension(:), intent(out) :: 
     $   f( size(n_arr), nsteps )
!
!     LOCAL VARIABLES:
      integer 
     $   nt, i, k, j, nlamb, m, n
      real(wp)
     $   dt  
      real(wp), dimension(:), allocatable ::
     $   t, r, r_prime, v, rw, dw, d0, d1, d2
!
!
      nlamb = size(lamb)
      if ( nlamb .ne. size(m_arr) ) return 
      dt = dt0  
      do j = 1, nsteps
         dt = dt / 2
         nt = floor(1.0_wp / dt) - 1 
         allocate ( 
     $      t(nt), r(nt), r_prime(nt), v(nt), 
     $      rw(nt), dw(nt), d0(nt), d1(nt), d2(nt) ) 
         do k = 1, nt
            t(k) = k*dt 
            r(k) = r_func_wp ( gamt, t(k) ) 
            r_prime(k) = r1_func_wp ( gamt, t(k) ) 
            rw(k) = r_prime(k) * r(k)**3
         enddo
         if ( ivf .eq. 0 ) then 
            do k = 1, nt
               v(k) = v_func_cocam_wp ( r(k) )
            enddo
         else if ( ivf .eq. 1 ) then 
            do k = 1, nt
               v(k) = v_func_cocam_rkpotential_dp ( r(k) ) 
            enddo
         endif 
         do i = 1, nlamb
            m = m_arr(i)
            n = n_arr(i)
            call calc_exciton_wave_r_nm ( 
     $           m, n, lamb(i), r, d0, d1, d2 ) 
            f(i,j) = 
     $      dot_product(
     $         -r*d2 - d1 + r*v*d0,  
     $         d0*r_prime  
     $      ) * dt * alpha 
         enddo 
         deallocate (
     $      t, r, r_prime, v, 
     $      rw, dw, d0, d1, d2 ) 
      enddo 
      return 
      end subroutine  
!----------------------------------------------------------------------
      subroutine entry_to_calculate_dnm
      implicit none 
!
      write(*,'(/,A,/)') 
     $   "Calculating D_nm and D'_nm using Eq (4): (for all V)"
      call evaltime ( 0, t2 )
      m_param = m_inp 
      do j = m_inp+1, nmax
         call calc_dnm_eq4 (  
     $        m_param, j, bnm(j:j), 
     $        dnm(j:j), ddnm(j:j) )
      enddo 
      call evaltime ( 1, t2 )
      write(*,'("Dnm1, Elapsed Time:",1x,1pe12.5,1x,"(sec)",/)') t2
      return 
      end subroutine 
!----------------------------------------------------------------------
      end program 
!----------------------------------------------------------------------
!
!
