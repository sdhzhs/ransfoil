Module Aero2DCOM
use ISO_C_BINDING
implicit none

real(8),parameter::Pi=3.1415926535897932e+0,R=8.31,Ma=0.029,mu0=1.716e-5,Ti=273.11,Si=110.56,g=9.8,gama=1.4,Prt=0.85,kapa=0.4187,&
Ep=9.793,Cks=0.5,Cb1=0.1355,Cb2=0.622,sigman=2.0/3,Cw2=0.3,Cw3=2.0,Cnu1=7.1,Cw1=Cb1/kapa**2+(1+Cb2)/sigman,C1e=1.44,C2e=1.92,&
Cu=0.09,sigmak=1.0,sigmae=1.3,sigmak1=1.176,sigmak2=1.0,sigmaw1=2.0,sigmaw2=1.168,alpha1=0.31,betai1=0.075,betai2=0.0828,&
alphastarf=1.0,alpha0=1./9,betastarf=0.09,Rbeta=8.0,Rk=6.0,Rw=2.95,Zetastar=1.5,Mt0=0.25
integer(C_INT),parameter::INV=0,LAM=1,SA=2,KE=3,SST=4,INCOM=0,COM=1,WF=0,LR=1,VELX=0,VELY=1,PRES=2,DPRES=3,TEMP=4,TURBNU=5,TURBK=6,TURBE=7,&
TURBW=8,MUX=9,MUY=10,MVX=11,MVY=12,DENS=13,ALLFIX=0,VINPOUT=1,SIMPLE=0,SIMPLEC=1,COUP=2,FUP=0,SUP=1,QUICK=2,TVD=3,CDS=4,SORGS=0,PBICG=1,&
FIXED=0,FLUX=1,CTYPE=0,OTYPE=1,INITBC=0,INITFILE=1,INITMEM=2,ORIVEL=0,PARVEL=1,LOGLAW=0,GENLAW=1,STEADY=0,PSEUDO=1,UNSTEADY=2,GTS=0,LTS=1

save
integer(C_INT),bind(C)::Ip,Jp,Ic,Jc,Ib1,Ib2,Is,Ie,Iwd,Iwu,Iw,Iw0,Ifd,maxs
integer(C_INT),bind(C)::TurmodFlag,ProctrlFlag,WalltreatFlag,FstypeFlag,solctrlFlag,DiscretFlag,denfaceFlag,LinsolFlag,TmptypeFlag,gtypeFlag,InitFlag,&
EvolveFlag,TstypeFlag,wallfunutype,wallfunktype
logical(C_BOOL),bind(C)::PntctrlFlag,EnergyFlag,visheatFlag,StagFlag,MatairFlag,sstlowre
character(8) Proctrl,Energy,visheat,Turmod,Walltreat,solctrl,Discret,denface,Init,Stag,Pntctrl,Linsol,Tmptype,Fstype,gtype,Matair,&
Evolve,Tstype
character(64) filename(9),dir,matfile
real(C_DOUBLE),bind(C)::dx,dy,fd,fb,eb,lfar,delta,Rau,Rap,Rae,Rat,Co,Vfar,AoA,Ta,Mfi,Ttot,Tf,Qf,Po,ksi,Itur,tvr,c,Ui,Vi,rhoi,mui,Tki,Tei,Twi,Tni,&
ca,ka,Vs,Re,Mach,rmsu,rmsv,rmst,rmsn,rmsk,rmse,rmsw,rmsm,Cl,Cd,Cf,Cm,Xpc,Ypc
real(8),allocatable,target,dimension(:,:)::rho,mu,P,dP,U,V,T,Tn,Tk,Te,Tw,mut,rho0,U0,V0,T0,Tn0,Tk0,Te0,Tw0,Pr,Pc,b,bu,bv,Xg,Yg,Xc,Yc,Xga,Xgk,Yga,Ygk,&
dk,da,Jg,a1,y1,b1,d,deltat,Un,Vn,dwno,duk,dva,Unk,Vna,Ux,Uy,Vx,Vy,Px,Py,dPx,dPy,Tnx,Tny,Tkx,Tky,Twx,Twy,muxx,muxy,muyx,mvxy,mvyx,mvyy,rhok,rhoa,&
sigmatk,sigmatw
real(8),allocatable,target,dimension(:,:,:)::aM,auM,aupM,avpM,apuM,apvM
real(8),allocatable,target,dimension(:)::Xwd,Ywd,Xwu,Ywu,Xwp,Ywp,Xwp0,Ywp0,Xw,Yw,Yp,DR,Sw,ks,Q,Yplus,Ystar,ustar,Uplus,Tplus,hcv,Ax,Ay
real(8),allocatable,target,dimension(:)::Clrec,Cdrec,Cfrec,Cmrec,Xpcrec,Ypcrec
real(8),allocatable,target,dimension(:,:)::Pnw,Unw,Vnw,Tnw,mutnw,hcvnw,Axnw,Aynw,Ypnw
character(C_CHAR),bind(C)::cfilename(64),cdir(64),cmatfile(64)
real(C_DOUBLE),pointer::fXwd(:),fYwd(:),fXwu(:),fYwu(:),fXwp0(:),fYwp0(:)
type(C_PTR),bind(C)::cXwd,cYwd,cXwu,cYwu,cXwp0,cYwp0,cXw,cYw,cSw,cYplus,cYstar,chcv,cAx,cAy
type(C_PTR),bind(C)::cXg,cYg,cXc,cYc,crho,cmu,cP,cVx,cVy,cT,cTn,cTk,cTe,cTw,cmut

! Below is a list of common identifiers in aero2dcom module
! =========================================================
! characters variables
! identifier name        meaning
! Proctrl                control parameter, configure whether using compressible algorithm
! Energy                 control parameter, configure whether including energy equation
! visheat                control parameter, configure whether including the viscous heating terms
! Turmod                 control parameter, configure the turbulence model
! Walltreat              control parameter, configure the wall treatment method
! solctrl                control parameter, configure the algorithm of velocity-pressure coupling
! Discret                control parameter, configure the spatial schemes of convective terms
! denface                control parameter, configure the interpolation scheme of density
! Init                   control parameter, configure whether using a data file for initialization
! Stag                   control parameter, configure whether using the stagnation values for initialization
! Pntctrl                control parameter, configure whether using control points based parametric spline curve to decribe airfoil
! Linsol                 control parameter, configure the type of linear solver for discretized convective-diffusion equations
! Tmptype                control parameter, configure the type of boundary condition for wall temperature
! Fstype                 control parameter, configure the type of boundary condition for free stream
! gtype                  control parameter, configure the topological type of generating mesh
! Matair                 control parameter, configure whether the material of fluid is air
! dir                    directory name of output files
! matfile                material property filename of incompressible fluid
! -----------------------------------------------------
! characters arrays
! identifier name        meaning
! filename               file name array
! filename(1)            aerofoil coordinates filename
! filename(9)            data filename for initialization
! --------------------------------------------------------
! integer variables
! identifier name        meaning
! Ip,Jp                  number of gird points in corresponding directions
! Ic,Jc                  number of gird cells in corresponding directions
! Ib1,Ib2                lower and upper index of gird cells on airfoil
! Is,Ie                  starting and ending index of internal gird cells
! Iwd,Iwu                number of gird points on lower and upper airfoil
! Iw0                    number of control points on airfoil
! Iw                     number of grid points on whole airfoil
! Ifd                    layers of near wall mesh
! maxs                   maximum iteration steps
! ----------------------------------------------
! floating-point variables
! identifier name        meaning
! dx,dy                  spatial step size in corresponding directions of computational space
! fd                     dimensionless near wall mesh spacing
! fb                     dimensionless mesh spacing near leading edge
! eb                     dimensionless mesh spacing near trailing edge
! lfar                   ratio of far field distance to chord length
! delta                  minimum residual
! Rau                    relaxation factor of velocity
! Rap                    relaxation factor of pressure
! Rae                    relaxation factor of temperature
! Rat                    relaxation factor of turbulence
! Vfar                   free stream velocity
! AoA                    angle of attack
! Ta                     static temperature of free stream
! Tf                     wall temperature
! Qf                     wall heat flux
! Po                     static pressure of free stream
! ksi                    equivalent sand grain roughness
! Itur                   turbulence intensity of free stream
! tvr                    turbulent viscosity ratio of free stream
! c                      chord length
! ca                     specifiac heat capacity of fluid
! ka                     thermal conductivity of fluid
! Vs                     speed of sound of free stream
! Re                     Reynolds number of free stream
! Mach                   Mach number of free stream
! Cl                     lift coefficient
! Cd                     drag coefficient
! Cf                     friction coefficient
! Cm                     pitching moment coefficient
! Xpc,Ypc                X-Y coordinates of pressure center
! ---------------------------------------------------------
! one-dimensional floating-point arrays
! identifier name        meaning
! Xwd,Ywd,Xwu,Ywu        X-Y coordinates of grid points on lower and upper airfoil
! Xwp0,Ywp0              X-Y coordinates of control points on whole airfoil
! Xwp,Ywp                X-Y coordinates of grid points on whole airfoil
! Xw,Yw                  X-Y coordinates of cells center on airfoil
! Sw                     curve length on airfoil
! Yplus,Ystar            dimensionless wall distance
! hcv                    surface heat transfer coefficient
! Ax,Ay                  X-Y components of wall shear stress
! ----------------------------------------------------------
! two-dimensional floating-point arrays
! identifier name        meaning
! Xg,Yg                  X-Y coordinates of grid points in structured mesh
! Xc,Yc                  X-Y coordinates of cells center in structured mesh
! rho                    density field
! mu                     molecular viscosity field
! P                      pressure field
! dP                     correctional pressure field
! U,V                    X-Y components of velocity field
! T                      temperature field
! Tn                     modified turbulent viscosity field
! Tk                     turbulence kinetic energy field
! Te                     turbulence dissipation rate field
! Tw                     turbulence specific dissipation rate field
! mut                    turbulent viscosity field
! b                      source term field or right-hand side term field
! ----------------------------------------------------------
! three-dimensional floating-point arrays
! identifier name        meaning
! aM                     coefficient matrix for linear equations

! The identifiers with prefix `c' is the C partners of the corresponding Fortran variables，
! and characters names with suffix `Flag' is the integer flags for the corresponding characters
! variables of control parameters. 
! ========================================================================================

contains

real(8) function interpl(phi0,phi1,d0,d1)
implicit none
real(8) phi0,phi1,d0,d1

interpl=(d1*phi0+d0*phi1)/(d0+d1)

end function interpl

end Module Aero2DCOM