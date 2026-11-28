```text
VARIATIONAL RYDBERG EXCITON MODEL (VAREX) CODES

This code performs all numerical calculations for the paper:

       Variational Approach to Model for Rydberg Excitons
       in Atomically Thin Semiconductors
    by 
       Hoang Ngoc Cam, Tran Vu Dong, Tran Quoc Viet, 
       Nguyen Quang Hung, and Vladimir A. Osipov.


Compile:
    gfortran -O3 main_varex.f  -o a.exe

Usage:
   ./a.exe

Run:
   ./a.exe ivf=0 m=0 nmax=11 eps1=3.8 eps2=1.0 d=0.646 eps=16.8 mur=0.35
   
Herein 
   
   ivf=0         define the potential function, e.g.:
                 + ivf=0: V=V_eh
                 + ivf=1: V=V_RK
   m=0           define the index m, e.g., m=0,1,2,...
   nmax=11       define the max index of n, m+1<=n<=nmax
   eps1=4.5      define dielectric constant epsilon_1=4.5
   eps2=4.5      define dielectric constant epsilon_2=4.5
   d=0.646       define thickness of semiconductor sheet
   eps=16.8      define the dielectric constant epsilon=16.8
   mur=0.35      define the exciton reduced mass mu_r=mur*m_0
   flag_dnm=T    compare Dnm obtained from two methods
   flag_ortho=T  check <Rnm Rnm> for various lambda values
   flag_fobj=T   check <Rnm H_r Rnm> vs lambda, given m,n
   flag_ord=T    check the accuracy of <Rnm H_r Rnm>
   flag_eq7=T    verify Eq. (7) for |E_nm| = ... ?
   cname="mose2" or "mos2", "wse2", "ws2" some case names
   
MoSe2: cname="mose2"  <=> d=0.7 eps=16.8 mur=0.35
   ./a.exe ivf=0 m=0 nmax=11 eps1=4.5 eps2=4.5 cname="mose2"
   
MoS2: cname="mos2"    <=> d=0.65 eps=15.4 mur=0.275
   ./a.exe ivf=0 m=0 nmax=11 eps1=4.5 eps2=4.5 cname="mos2"
   
WSe2: cname="wse2"    <=> d=0.7 eps=15.3 mur=0.2
   ./a.exe ivf=0 m=0 nmax=11 eps1=4.5 eps2=4.5 cname="wse2"
   
WS2: cname="ws2"      <=> d=0.7 eps=14.0 mur=0.175
   ./a.exe ivf=0 m=0 nmax=11 eps1=4.5 eps2=4.5 cname="ws2"
```
