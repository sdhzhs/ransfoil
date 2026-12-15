Subroutine Initial
use Aero2DCOM
implicit none
integer i,ioerr
character(128) ioerrmsg
real(8) Tni0

if(MatairFlag) then
 ca=1006.43
 if(ProctrlFlag==COM.and.FstypeFlag==VINPOUT) then
  Call Calcminpout
 else
  rhoi=Po*Ma/(R*Ta)
 end if
 ka=0.00008*(Ta-273.15)+0.0244
 mui=mu0*(Ta/Ti)**1.5*(Ti+Si)/(Ta+Si)
 Vs=sqrt(gama*R*Ta/Ma)
else
 Call ReadMat
end if
Ui=Vfar*cos(AoA*Pi/180)
Vi=Vfar*sin(AoA*Pi/180)
Re=rhoi*Vfar*c/mui
Mach=Vfar/Vs
if(TurmodFlag==SA) then
 Tni=1
 DO i=1,100
  Tni0=Tni
  Tni=Tni-((rhoi/mui)**3*Tni**4-tvr*(rhoi/mui)**2*Tni**3-mui*tvr*Cnu1**3/rhoi)/(4*(rhoi/mui)**3*Tni**3-&
  3*tvr*(rhoi/mui)**2*Tni**2)
  if(abs(Tni-Tni0)<1e-8) exit
 end DO
else if(TurmodFlag==KE) then
 Tki=1.5*(Vfar*Itur)**2
 Tei=rhoi*Cu*Tki**2/(mui*tvr)
else if(TurmodFlag==SST) then
 Tki=1.5*(Vfar*Itur)**2
 Twi=rhoi*Tki/(mui*tvr)
end if
if(InitFlag==INITFILE) then
 open(unit=1,file=filename(9),form='unformatted',status='old',IOSTAT=ioerr,IOMSG=ioerrmsg)
 if(ioerr>0) stop ioerrmsg
  read(1,iostat=ioerr,IOMSG=ioerrmsg) U
  read(1,iostat=ioerr,IOMSG=ioerrmsg) U
  read(1,iostat=ioerr,IOMSG=ioerrmsg) U
  read(1,iostat=ioerr,IOMSG=ioerrmsg) V
  read(1,iostat=ioerr,IOMSG=ioerrmsg) P
  read(1,iostat=ioerr,IOMSG=ioerrmsg) T
  read(1,iostat=ioerr,IOMSG=ioerrmsg) rho
  if(TurmodFlag==SA) then
   read(1,iostat=ioerr,IOMSG=ioerrmsg) Tn
  else if(TurmodFlag==KE) then
   read(1,iostat=ioerr,IOMSG=ioerrmsg) Tk
   read(1,iostat=ioerr,IOMSG=ioerrmsg) Te
  else if(TurmodFlag==SST) then
   read(1,iostat=ioerr,IOMSG=ioerrmsg) Tk
   read(1,iostat=ioerr,IOMSG=ioerrmsg) Tw
  end if
  if(ioerr>0) STOP ioerrmsg
 close(1)
 print *,'Read initial data completed!'
else if(InitFlag==INITBC) then
 if(.not.StagFlag) then
  U=Ui
  V=Vi
  P=0
  T=Ta
 else if(StagFlag) then
  U=0.1
  V=0.1
  P=Po*(1+(gama-1)/2*Mach**2)**(gama/(gama-1))-Po
  T=Ta*(1+(gama-1)/2*Mach**2)
 end if
 if(TurmodFlag==SA) then
  Tn=Tni
 else if(TurmodFlag==KE) then
  Tk=Tki
  Te=Tei
 else if(TurmodFlag==SST) then
  Tk=Tki
  Tw=Twi
 end if
end if
U(:,Jc)=Ui
V(:,Jc)=Vi
P(:,Jc)=0
T(:,Jc)=Ta
if(Is>1) then
 U(1,:)=Ui
 U(Ic,:)=Ui
 V(1,:)=Vi
 V(Ic,:)=Vi
 P(1,:)=0
 P(Ic,:)=0
 T(1,:)=Ta
 T(Ic,:)=Ta
end if
if(TurmodFlag==SA) then
 Tn(:,Jc)=Tni
 if(Is>1) then
  Tn(1,:)=Tni
  Tn(Ic,:)=Tni
 end if
else if(TurmodFlag==KE) then
 Tk(:,Jc)=Tki
 Te(:,Jc)=Tei
 if(Is>1) then
  Tk(1,:)=Tki
  Tk(Ic,:)=Tki
  Te(1,:)=Tei
  Te(Ic,:)=Tei
 end if
else if(TurmodFlag==SST) then
 Tk(:,Jc)=Tki
 Tw(:,Jc)=Twi
 if(Is>1) then
  Tk(1,:)=Tki
  Tk(Ic,:)=Tki
  Tw(1,:)=Twi
  Tw(Ic,:)=Twi
 end if
end if
if(InitFlag==INITBC) then
 if(MatairFlag) then
  rho=(Po+P)*Ma/(R*T)
 else
  rho=rhoi
 end if
end if
ks=ksi
if(TurmodFlag==INV) then
 mu=0
else if(MatairFlag) then
 mu=mu0*(T/Ti)**1.5*(Ti+Si)/(T+Si)
else
 mu=mui
end if
Pr=mu*ca/ka
Pc=9.24*((Pr/Prt)**0.75-1)*(1+0.28*exp(-0.007*Pr/Prt))
dP=0
Call Derivatives(VELX)
Call Derivatives(VELY)
Call Derivatives(PRES)
Call Derivatives(TEMP)
if(ProctrlFlag==COM) Call Derivatives(DENS)
if(TurmodFlag==SA.and.WalltreatFlag==LR) then
 d=d+0.03*ksi
end if
Call Turvis
Call FluxI

U0=U
V0=V
T0=T
if(TurmodFlag==SA) then
 Tn0=Tn
 Call Derivatives(TURBNU)
else if(TurmodFlag==KE) then
 Tk0=Tk
 Te0=Te
 Call Derivatives(TURBK)
 Call Derivatives(TURBE)
else if(TurmodFlag==SST) then
 Tk0=Tk
 Tw0=Tw
 Call Derivatives(TURBK)
 Call Derivatives(TURBW)
end if
end Subroutine Initial

Subroutine Calctimestep_global
use Aero2DCOM
implicit none
real(8) Xmin,Xmax,Ymin,Ymax,Volsum
real(8) L,Lvol,Lext,Uavr,Usavr,dtu,dtc

Xmin=minval(Xg)
Ymin=minval(Yg)
Xmax=maxval(Xg)
Ymax=maxval(Yg)
Volsum=sum(Vol)
Lvol=sqrt(Volsum)
Lext=max(Xmax-Xmin,Ymax-Ymin)
L=max(Lvol,Lext)
Uavr=sum(sqrt(U**2+V**2))/(Ic*Jc)
Usavr=sum(sqrt(gama*R*T/Ma))/(Ic*Jc)

dtu=0.3*L/Uavr
dtc=1d+5
if(ProctrlFlag==COM.and.Mach>0.3) dtc=0.3*L/Usavr

deltat=Co*1d-2*min(dtu,dtc)

end Subroutine Calctimestep_global

Subroutine Calctimestep_local
use Aero2DCOM
implicit none
integer i,j
real(8) epsi,dtc,dtd,gc

epsi=1d-15
gc=5d-1

!deltat=Co*sqrt(Vol/(U**2+V**2))
!if(ProctrlFlag==COM.and.Mach>0.3) deltat=min(deltat,Co*sqrt(Vol/(gama*R*T/Ma)))

DO j=1,Jc
 DO i=1,Ic
  dtc=Vol(i,j)/(abs(Unk(i,j))+abs(Unk(i+1,j))+abs(Vna(i,j))+abs(Vna(i,j+1))+epsi)
  dtd=gc*rho(i,j)*Vol(i,j)**2/((mu(i,j)+mut(i,j))*2*(dk(i,j)**2+da(i,j)**2))
  deltat(i,j)=Co*dtc*dtd/(dtc+dtd)
 end DO
end DO

end Subroutine Calctimestep_local

Subroutine Calcminpout
use Aero2DCOM
implicit none
real(8) a

a=(Mfi*R/Ma)**2/(2*ca*Po**2)
Ta=(sqrt(4*a*Ttot+1)-1)/(2*a)
rhoi=Po*Ma/(R*Ta)
Vfar=Mfi/rhoi
end Subroutine Calcminpout
