Subroutine RMS(F,F0,Ip,Jp,rmsf)
implicit none
integer i,j,Ip,Jp
real(8) rmsf,F(Ip,Jp),F0(Ip,Jp),res(Ip,Jp)
DO j=1,Jp
 DO i=1,Ip
 if(abs(F0(i,j))>0) then
  res(i,j)=abs((F(i,j)-F0(i,j))/F0(i,j))
 else
  res(i,j)=abs(F(i,j)-F0(i,j))
 end if
 end DO
end DO
rmsf=sum(res)/(Ip*Jp)
end Subroutine RMS

Subroutine BC_VINPOUT_S(F,Vn,Ic,Jc,Ib)
implicit none
integer i,Ic,Jc,Ib
real(8) F(Ic,Jc),Vn(Ic)
if(Ib>1) then
 !$OMP WORKSHARE
 F(1,1:Jc)=F(2,1:Jc)
 F(Ic,1:Jc)=F(Ic-1,1:Jc)
 !$OMP END WORKSHARE
end if
!$OMP DO
DO i=1,Ic
 if(Vn(i)>0) F(i,Jc)=F(i,Jc-1)
end DO
!$OMP END DO
end Subroutine BC_VINPOUT_S

Subroutine BC_VINPOUT_P(F,Vn,Ic,Jc)
implicit none
integer i,Ic,Jc
real(8) F(Ic,Jc),Vn(Ic)
!$OMP DO
DO i=1,Ic
 if(Vn(i)<0) F(i,Jc)=F(i,Jc-1)
end DO
!$OMP END DO
end Subroutine BC_VINPOUT_P

Subroutine BC_MINPOUT
use Aero2DCOM
implicit none
integer i
real(8) a

!$OMP DO
DO i=1,Ic
 if(Vn(i,Jc)<0.and.Mach<1) then
  P(i,Jc)=P(i,Jc-1)
  a=(Mfi*R/Ma)**2/(2*ca*(Po+P(i,Jc))**2)
  T(i,Jc)=(sqrt(4*a*Ttot+1)-1)/(2*a)
  rho(i,Jc)=(Po+P(i,Jc))*Ma/(R*T(i,Jc))
  Vfar=Mfi/rho(i,Jc)
  U(i,Jc)=Vfar*cos(AoA*Pi/180)
  V(i,Jc)=Vfar*sin(AoA*Pi/180)
  Un(i,Jc)=U(i,Jc)*Yga(i,Jc)-V(i,Jc)*Xga(i,Jc)
  Vn(i,Jc)=V(i,Jc)*Xgk(i,Jc)-U(i,Jc)*Ygk(i,Jc)
 else if(Vn(i,Jc)<0.and.Mach>=1) then
  P(i,Jc)=0
  rho(i,Jc)=Po*Ma/(R*T(i,Jc))
 end if
end DO
!$OMP END DO
end Subroutine BC_MINPOUT