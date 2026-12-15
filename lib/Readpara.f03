Subroutine Readpara(libmod,scptname)
use Aero2DCOM
implicit none
character(1) ch
character(*) libmod,scptname
character(128) ioerrmsg
integer stat
if(libmod=='S'.or.libmod=='M') then
 open(unit=10,file=scptname,status='old',IOSTAT=stat,IOMSG=ioerrmsg)
 if(stat>0) stop ioerrmsg
  read(10,*) ch
  read(10,*) filename(1)
  read(10,*) ch
  read(10,*) Pntctrl
  read(10,*) ch
  read(10,*) Proctrl
  read(10,*) ch
  read(10,*) Energy
  if(Energy=='Y') then
   read(10,*) ch
   read(10,*) visheat
  end if
  read(10,*) ch
  read(10,*) Turmod
  if(Turmod=='sa'.or.Turmod=='sst') then
   read(10,*) ch
   read(10,*) Walltreat
  end if
  read(10,*) ch
  read(10,*) solctrl
  read(10,*) ch
  read(10,*) Discret
  if(Proctrl=='com') then
   read(10,*) ch
   read(10,*) denface
  end if
  read(10,*) ch
  read(10,*) Linsol
  if(Energy=='Y') then
   read(10,*) ch
   read(10,*) Tmptype
  end if
  read(10,*) ch
  read(10,*) Init
  if(Init=='Y') then
   read(10,*) ch
   read(10,*) filename(9)
  else if(Init=='N') then
   read(10,*) ch
   read(10,*) Stag
  end if
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) maxs
  if(stat>0) STOP 'max iter num: '//ioerrmsg
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) delta
  if(stat>0) STOP 'min residue: '//ioerrmsg
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Rau
  if(stat>0) STOP 'relax u: '//ioerrmsg
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Rap
  if(stat>0) STOP 'relax p: '//ioerrmsg
  if(Energy=='Y') then
   read(10,*) ch
   read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Rae
   if(stat>0) STOP 'relax e: '//ioerrmsg
  end if
  if(Turmod/='inv'.and.Turmod/='lam') then
   read(10,*) ch
   read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Rat
   if(stat>0) STOP 'relax tur: '//ioerrmsg
  end if
  if(Pntctrl=='Y') then
   read(10,*) ch
   read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Iw
   if(stat>0) STOP 'nump on profile: '//ioerrmsg
   read(10,*) ch
   read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) fb
   if(stat>0) STOP 'fd on LE: '//ioerrmsg
   read(10,*) ch
   read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) eb
   if(stat>0) STOP 'fd on TE: '//ioerrmsg
  end if
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) fd
  if(stat>0) STOP 'fd normal: '//ioerrmsg
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Ifd
  if(stat>0) STOP 'numlay normal: '//ioerrmsg
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Jp
  if(stat>0) STOP 'nump normal: '//ioerrmsg
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) c
  if(stat>0) STOP 'chord length: '//ioerrmsg
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Vfar
  if(stat>0) STOP 'velocity: '//ioerrmsg
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) AoA
  if(stat>0) STOP 'AoA: '//ioerrmsg
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Ta
  if(stat>0) STOP 'Free Temp: '//ioerrmsg
  if(Tmptype=='fixed') then
    read(10,*) ch
    read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Tf
    if(stat>0) STOP 'Wall Temp: '//ioerrmsg
  else if(Tmptype=='flux') then
    read(10,*) ch
    read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Qf
    if(stat>0) STOP 'Wall Flux: '//ioerrmsg
  end if
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Po
  if(stat>0) STOP 'ambient press: '//ioerrmsg
  if(Turmod=='ke'.or.Turmod=='sst') then
   read(10,*) ch
   read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Itur
   if(stat>0) STOP 'tur intensity: '//ioerrmsg
   read(10,*) ch
   read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) tvr
   if(stat>0) STOP 'tur ratio: '//ioerrmsg
  else if(Turmod=='sa') then
   read(10,*) ch
   read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) tvr
   if(stat>0) STOP 'tur ratio: '//ioerrmsg
  end if
  read(10,*) ch
  read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) ksi
  if(stat>0) STOP 'rough: '//ioerrmsg
  read(10,*) ch
  read(10,*) dir
  read(10,*,IOSTAT=stat) ch
  if(is_iostat_end(stat)) then
   lfar=10
  else
   read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) lfar
   if(stat>0) STOP 'far to chord ratio: '//ioerrmsg
  end if
  read(10,*,IOSTAT=stat) ch
  if(is_iostat_end(stat).or.stat>0) then
   Fstype='allfixed'
  else
   read(10,*) Fstype
  end if
  read(10,*,IOSTAT=stat) ch
  if(is_iostat_end(stat).or.stat>0) then
   gtype='C'
  else
   read(10,*) gtype
  end if
  read(10,*,IOSTAT=stat) ch
  if(is_iostat_end(stat).or.stat>0) then
   Matair='Y'
  else
   read(10,*) Matair
  end if
  if(Matair=='N') then
   read(10,*) ch
   read(10,*) matfile
  end if
  read(10,*,IOSTAT=stat) ch
  if(is_iostat_end(stat).or.stat>0) then
   Evolve='steady'
  else
   read(10,*) Evolve
  end if
  if(Evolve/='steady') then
   read(10,*) ch
   read(10,*,IOSTAT=stat,IOMSG=ioerrmsg) Co
   if(stat>0) STOP 'Courant number: '//ioerrmsg
   read(10,*,IOSTAT=stat) ch
   if(is_iostat_end(stat).or.stat>0) then
    Tstype='global'
   else
    read(10,*) Tstype
   end if
  end if
 close(10)
else if(libmod=='I') then
 print *,'Input a name of airfoil coordinates file(1D XYZ/CPT):'
 read *,filename(1)
 print *,'Using control points based parametric spline(Y/N)?'
 read *,Pntctrl
 print *,'Select air property(com/incom):'
 read *,Proctrl
 print *,'Solve Energy equation(Y/N)?'
 read *,Energy
 if(Energy=='Y') then
  print *,'Include Viscous Heating(Y/N)?'
  read *,visheat
 end if
 print *,'Select turbulence model(inv/lam/sa/ke/sst):'
 read *,Turmod
 if(Turmod=='sa'.or.Turmod=='sst') then
  print *,'Select wall treatment method(wf/lr):'
  read *,Walltreat
 end if
 print *,'Select coupling algorithm(SIMPLE/SIMPLEC/Coupled):'
 read *,solctrl
 print *,'Select discretization scheme(1upwind/2upwind/Fromm/Quick/tvd):'
 read *,Discret
 if(Proctrl=='com') then
  print *,'Select density interpolation scheme(center/1upwind/2upwind/Fromm/Quick/tvd):'
  read *,denface
 end if
 print *,'Select type of linear solver for convective-diffusion equations(sor/pbicg):'
 read *,Linsol
 if(Energy=='Y') then
   print *,'Set boundary condition type of tempreture(fixed/flux):'
   read *, Tmptype
 end if
 print *,'Initialize from a file(Y/N)?'
 read *,Init
 if(Init=='Y') then
  print *,'Input a file name for initialization:'
  read *,filename(9)
 else if(Init=='N') then
  print *,'Initialize using stagnation values(Y/N)?'
  read *,Stag
 end if
 print *,'Input maximum iteration steps:'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) maxs
 if(stat>0) STOP ioerrmsg
 print *,'Input minimum residual of iteration:'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) delta
 if(stat>0) STOP ioerrmsg
 print *,'Input relaxation factor of velocity:'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Rau
 if(stat>0) STOP ioerrmsg
 print *,'Input relaxation factor of pressure:'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Rap
 if(stat>0) STOP ioerrmsg
 if(Energy=='Y') then
  print *,'Input relaxation factor of temperature:'
  read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Rae
  if(stat>0) STOP ioerrmsg
 end if
 if(Turmod/='inv'.and.Turmod/='lam') then
  print *,'Input relaxation factor of turbulence:'
  read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Rat
  if(stat>0) STOP ioerrmsg
 end if
 if(Pntctrl=='Y') then
   print *,'Input number of grid points on whole airfoil(interpolation based on parametric spline):'
   read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Iw
   if(stat>0) STOP ioerrmsg
   print *,'Input dimensionless mesh spacing near leading edge:'
   read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) fb
   if(stat>0) STOP ioerrmsg
   print *,'Input dimensionless mesh spacing near trailing edge:'
   read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) eb
   if(stat>0) STOP ioerrmsg
 end if
 print *,'Input dimensionless near wall mesh spacing:'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) fd
 if(stat>0) STOP ioerrmsg
 print *,'Input layers of uniform near wall mesh:'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Ifd
 if(stat>0) STOP ioerrmsg
 print *,'Input total number of grid points normal to the airfoil surface:'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Jp
 if(stat>0) STOP ioerrmsg
 print *,'Input chord length(m):'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) c
 if(stat>0) STOP ioerrmsg
 print *,'Input velocity of free stream(m/s):'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Vfar
 if(stat>0) STOP ioerrmsg
 print *,'Input angle of attack(deg):'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) AoA
 if(stat>0) STOP ioerrmsg
 print *,'Input temperature of free stream(K):'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Ta
 if(stat>0) STOP ioerrmsg
 if(Tmptype=='fixed') then
   print *,'Input temperature of wall(K):'
   read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Tf
   if(stat>0) STOP ioerrmsg
 else if(Tmptype=='flux') then
   print *,'Input heat flux of wall(J/m^2s):'
   read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Qf
   if(stat>0) STOP ioerrmsg
 end if
 print *,'Input ambient pressure(Pa):'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Po
 if(stat>0) STOP ioerrmsg
 if(Turmod=='ke'.or.Turmod=='sst') then
  print *,'Input turbulence intensity of free stream:'
  read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) Itur
  if(stat>0) STOP ioerrmsg
  print *,'Input turbulent viscosity ratio of free stream:'
  read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) tvr
  if(stat>0) STOP ioerrmsg
 else if(Turmod=='sa') then
  print *,'Input turbulent viscosity ratio of free stream:'
  read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) tvr
  if(stat>0) STOP ioerrmsg
 end if
 print *,'Input wall roughness(m):'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) ksi
 if(stat>0) STOP ioerrmsg
 print *,'Input a directory of output files:'
 read *,dir
 print *,'Input ratio of far field distance to chord length:'
 read (*,*,IOSTAT=stat,IOMSG=ioerrmsg) lfar
 if(stat>0) STOP ioerrmsg
 print *,'Set boundary condition type of free stream(allfixed/vinpout):'
 read *,Fstype
 print *,'Input topological type of generating mesh(C/O):'
 read *,gtype
 print *,'Is the materials of fluid air(Y/N)?'
 read *,Matair
 if(Matair=='N') then
  print *,'Input a name of material properties file:'
  read *,matfile
 end if
 print *,'Set nonlinear iteration method(steady/pseudo):'
 read *,Evolve
 if(Evolve/='steady') then
  print *,'Input Courant number for global/local pseudo-transient iteration:'
  read(*,*,IOSTAT=stat,IOMSG=ioerrmsg) Co
  if(stat>0) STOP ioerrmsg
  print *,'Input type of time step method(global/local):'
  read *,Tstype
 end if
end if
print *,'Read control parameters completed!'

Call ConvertToFlag
end Subroutine Readpara

Subroutine ConvertToFlag
use Aero2DCOM
implicit none

if(Turmod=='inv') then
 TurmodFlag=INV
else if(Turmod=='lam') then
 TurmodFlag=LAM
else if(Turmod=='sa') then
 TurmodFlag=SA
else if(Turmod=='ke') then
 TurmodFlag=KE
else if(Turmod=='sst') then
 TurmodFlag=SST
end if

if(Proctrl=='incom') then
 ProctrlFlag=INCOM
else if(Proctrl=='com') then
 ProctrlFlag=COM
end if

if(Walltreat=='wf') then
 WalltreatFlag=WF
else if(Walltreat=='lr') then
 WalltreatFlag=LR
end if

if(Fstype=='allfixed') then
 FstypeFlag=ALLFIX
else if(Fstype=='vinpout') then
 FstypeFlag=VINPOUT
end if

if(solctrl=='SIMPLE') then
 solctrlFlag=SIMPLE
else if(solctrl=='SIMPLEC') then
 solctrlFlag=SIMPLEC
else if(solctrl=='Coupled') then
 solctrlFlag=COUP
end if

if(Discret=='1upwind') then
 DiscretFlag=FUP
else if(Discret=='2upwind') then
 DiscretFlag=SUP
else if(Discret=='Fromm') then
 DiscretFlag=FROMM
else if(Discret=='Quick') then
 DiscretFlag=QUICK
else if(Discret=='tvd') then
 DiscretFlag=TVD
end if

if(denface=='center') then
 denfaceFlag=CDS
else if(denface=='1upwind') then
 denfaceFlag=FUP
else if(denface=='2upwind') then
 denfaceFlag=SUP
else if(denface=='Fromm') then
 denfaceFlag=FROMM
else if(denface=='Quick') then
 denfaceFlag=QUICK
else if(denface=='tvd') then
 denfaceFlag=TVD
end if

if(Linsol=='sor') then
 LinsolFlag=SORGS
else if(Linsol=='pbicg') then
 LinsolFlag=PBICG
end if

if(Tmptype=='fixed') then
 TmptypeFlag=FIXED
else if(Tmptype=='flux') then
 TmptypeFlag=FLUX
end if

if(gtype=='C') then
 gtypeFlag=CTYPE
else if(gtype=='O') then
 gtypeFlag=OTYPE
end if

if(Init=='Y') then
 InitFlag=INITFILE
else if(Init=='N') then
 InitFlag=INITBC
else if(Init=='A') then
 InitFlag=INITMEM
end if

if(Pntctrl=='Y') then
 PntctrlFlag=.true.
else if(Pntctrl=='N') then
 PntctrlFlag=.false.
end if

if(Energy=='Y') then
 EnergyFlag=.true.
else if(Energy=='N') then
 EnergyFlag=.false.
end if

if(visheat=='Y') then
 visheatFlag=.true.
else if(visheat=='N') then
 visheatFlag=.false.
end if

if(Stag=='Y') then
 StagFlag=.true.
else if(Stag=='N') then
 StagFlag=.false.
end if

if(Matair=='Y') then
 MatairFlag=.true.
else if(Matair=='N') then
 MatairFlag=.false.
end if

if(Evolve=='steady') then
 EvolveFlag=STEADY
else if(Evolve=='pseudo') then
 EvolveFlag=PSEUDO
else if(Evolve=='unsteady') then
 EvolveFlag=UNSTEADY
end if

if(Tstype=='global') then
 TstypeFlag=GTS
else if(Tstype=='local') then
 TstypeFlag=LTS
end if

!wallfunutype=ORIVEL
wallfunutype=PARVEL
wallfunktype=LOGLAW
sstlowre=.false.

if(ProctrlFlag==COM.and.FstypeFlag==VINPOUT) then
 Mfi=Vfar
 Ttot=Ta
end if

end Subroutine ConvertToFlag

Subroutine ReadMat
use Aero2DCOM
implicit none
integer stat
character(64) linestr

open(unit=11,file=matfile,status='old',IOSTAT=stat)
if(stat>0) STOP 'Error opening material file: '//matfile
DO
 read(11,'(A)',IOSTAT=stat) linestr
 if(stat==0) then
  call ParseLine(linestr,':')
 else
  exit
 end if
end DO
close(11)
print *,'Read material properties completed!'

end Subroutine ReadMat

Subroutine ParseLine(linestr,delim)
use Aero2DCOM
implicit none
character(*) linestr,delim
character(32) valuestr
integer i

i=index(linestr,delim)
valuestr=trim(adjustl(linestr(i+1:)))
Select Case(trim(adjustl(linestr(1:i-1))))
 Case('Density')
  read(valuestr,*) rhoi
 Case('Viscosity')
  read(valuestr,*) mui
 Case('SpecificHeat')
  read(valuestr,*) ca
 Case('ThermalConductivity')
  read(valuestr,*) ka
 Case('SpeedOfSound')
  read(valuestr,*) Vs
end Select

end Subroutine ParseLine
