program iso
!unified theoretical model for MJO
!Coded by Guosen Chen
!
 implicit none
 
 integer,parameter::nx=90
 integer,parameter::ny=40
 real(kind=8),parameter::pi=3.1415926D+00
 real(kind=8),parameter::r=6371000.0D+00
 real(kind=8),parameter::g=9.8D+00 
 !***********
 !2.5 min for Kuo, and 5 min for B-M and wave activity
 !10 min for transient boundary in B-M scheme
 !5 min for transient boundary in Kuo scheme
 !If finer horizontal resolution is used, dt should be smaller, also should use horizontal diffusion
 real(kind=8),parameter::dt=300.0D+00  
 !****************
 integer,parameter::nd=int(24*3600/dt)
 integer,parameter::no=int(6*3600/dt)
 integer,parameter::nt=nd*300 !number of days in simulation
 real(kind=8),parameter::dtheta=2.0D+00 !resolution in y direction in degree 
 real(kind=8),parameter::dlambda=4.0D+00 !resolution in x direction in degree
 real(kind=8),parameter::mlat=40.0D+00 !maximum latitude
 real(kind=8),parameter::nu=1.0D+00/(24.0D+00*3600.0D+00*12.0D+00)*1.0D+00 !Raighley friction coefficient
 real(kind=8),parameter::nu1=1.0D+00/(24.0D+00*3600.0D+00*12.0D+00)*1.0D+00 !newtonian cooling coefficient
 real(kind=8),parameter::h0=255.1D+00 !equivalent height
 real(kind=8),parameter::omega=2.0D+00*pi/(24.0D+00*3600.0D+00)
 real(kind=8),parameter::beta=2.0D+00*omega/r
 real(kind=8),parameter::ek=0.575D-05*1.0
 
 real(kind=8),parameter::ps=100000.0D+00
 real(kind=8),parameter::pe=90000.0D+00
 real(kind=8),parameter::p0=10000.0D+00
 real(kind=8),parameter::p1=30000.0D+00
 real(kind=8),parameter::p3=70000.0D+00
 real(kind=8),parameter::dp=(pe-p0)/2.0D+00
 real(kind=8),parameter::p2=pe-dp
 real(kind=8),parameter::d=(ps-pe)/(dp)*1.0D+00 !nondimentional boundary layer depth
 
 real(kind=8),parameter::ec=ek/0.25D+00!ek/d !Ekman coefficient
 
 real(kind=8),parameter::df=0.0D+05 !horizontal diffusion coefficient for u,v and h
 real(kind=8),parameter::df2=0.5D+05 !horizontal diffusion coefficient for water vaper
 real(kind=8),parameter::df3=0.0D+05 !horizontal diffusion coefficient for ub and vb
 real(kind=8),parameter::Rc=287.0D+00
 real(kind=8),parameter::Lc=2.5D+06
 real(kind=8),parameter::cp=1004.0D+00
 
 real(kind=8),parameter::b=0.88D+00 !precipation efficiency coefficient in Kuo-scheme
 real(kind=8),parameter::sstc=29.0D+00 !central SST
 real(kind=8),parameter::tao=6.0D+00*3600D+00
 real(kind=8),parameter::epsilon=0.16
 
 real(kind=8),parameter::qc=Rc*dp*b*Lc/(2.0D+00*cp*p2*g) !Heating coefficient for Kuo-scheme
 real(kind=8),parameter::d2=1.0D+00/tao
 real(kind=8),parameter::d1=Rc*Lc/(2.0*cp*p2)
 real(kind=8),parameter::qm=0.0D+00
 real(kind=8),parameter::alpha1=1.0D+00 !always be 1
 real(kind=8),parameter::alpha2=0.2D+00 !0.1 for BL only, 0.3 for Radiation, Evaporation added
 real(kind=8),parameter::alpha=-p2*cp/(Lc*Rc)*alpha2*2.0D+00 !Heating coefficient for B-M scheme
 real(kind=8),parameter::d0=0.00875 !nondimentional coeffictient for moisture dimension: q0=d0*dp/g
 real(kind=8),parameter::am=10.0D+00 
 real(kind=8),parameter::t0=1.0D+00/sqrt(beta*50.0D+00)
 real(kind=8),parameter::q0=d0*dp/g
 real(kind=8),parameter::gamma0=0.2D+00*15.0/(24.0*3600.0)/q0
 real(kind=8),parameter::hm=1.0D+00*q0/15.0/(24.0*3600.0)/am
 real(kind=8),parameter::dd=1.0D+00 !dd=1.0 for Kuo and B-M and wave activity, dd=0.0 for skeleton wave activity
 real(kind=8),parameter::d3=1.67D-07*0.0
 real(kind=8),parameter::d4=3.39D-07*0.0
 
 real(kind=8),parameter::Rou_s=1.225 !density at the surface
 real(kind=8),parameter::Ce=1.1D-3  !Heat exchange coefficient for evaporation
 
 
 real(kind=8),parameter::rl=0.1
 real(kind=8),parameter::rh=0.5
 real(kind=8),parameter::r_damp=5.0
 real(kind=8),parameter::r_damp2=1.0

 real(kind=8) u_c(nx,ny),v_c(nx,ny+1),h_c(nx,ny),u_d(nx,ny+1),v_d(nx,ny),h_d(nx,ny)
 real(kind=8) uc(nx,ny),vc(nx,ny+1),h(nx,ny+1),div(nx,ny)
 real(kind=8) q(nx,ny),pr(nx,ny),div_f(nx,ny),div_b(nx,ny),div_q(nx,ny),divb_q(nx,ny)
 real(kind=8) ub_c(nx,ny),vb_c(nx,ny+1),ub_d(nx,ny+1),vb_d(nx,ny)
 real(kind=8) ubc(nx,ny),vbc(nx,ny+1)
 real(kind=8) w_d(nx,ny),w_c(nx,ny),w_tend(nx,ny)
 real(kind=8) u(nx,ny),v(nx,ny),ub(nx,ny),vb(nx,ny)
 real(kind=8) Ic(nx,ny),Bc(nx,ny),Bc_y(ny),a_c(nx,ny),a_d(nx,ny),Fc(nx,ny)
 real(kind=8) lon,gamma(nx,ny),f_c(nx,ny),g_c(nx,ny),f_d(nx,ny),g_d(nx,ny),a_tmp(nx,ny)
 real(kind=8) qs(nx,ny),tao_coef(nx,ny),Bc2(nx,ny)
 integer t,icount,iswitch,iwater,iboundary,iadv_y,ilat,ismooth,inonlinear,ismoothb,ismoothw,ib,iwave,id,iheat,ilw,iadv_x,ia,ilon
 integer iGill,nk,im,iadv_y_bl,iadv_y_f,i,j,iqs,iradiative,iEvp
 
 real(kind=4) tmp

!setting model parameters
 icount=0 !counting of days in calculation
 iswitch=0 !Kuo scheme
 iwater=1 !B-M scheme
 iwave=0 !wave activity scheme
 iboundary=0 !1 for stationary boudary, 0 for transient boudary
 iadv_y=1 !meridional advection of moisture
 iadv_y_bl=1 !meridional advection of moisture by bondary layer wind, only meaningful if iadv_y=1
 iadv_y_f=1 !meridional advection of moisture by free atmosphere wind, only meaningful if iadv_y=1
 iadv_x=1 !zonal advection of moisture
 ilat=1 !meridional SST variation
 ilon=1 !zonal SST variation
 ismooth=1  !smooth of geopotential height and wind vectors, default 1
 iradiative=1 !radiative feedback
 iEvp=0 !Add evaporation
 !****************
 !smooth of boundary layer wind
 !typically, 0 for transient boundary and 1 for stationary boundary if B-M or wave acitivity schemes
 !or 0 for both transient and stationary boundary
 !always 1 for Kuo or 0 for kuo
 ismoothb=1
 !**************
 ismoothw=1 !smooth of water vapor, default 1
 inonlinear=0 !nonlinear or linear, 1 for nonlinear and 0 for linear
 ib=0 !always be 0
 iheat=0 !iheat=1 initial heating for 5 days (could be any days), iheat=0 initial Kelvin wave
 id=0 ! For iheat=1: id=1 Kuo, id=2 B-M, id=3 wave activity
 ilw=0 ! long wave approximation in boudary layer, ilw=1 long wave approximation, only effective when iboundary=1
 ia=0 !transfrom wave activity to its lowest meridional mode
 iGill=0 !Gill-pattern simualtion, iheat=1
 nk=2 !wave number for initiation, nk=1 for wavenumber one, nk=2 for wavenumber 2
 im=0 !meridional trucation of moisture in wave activity scheme, im=0 for m=0 trucation, im=2 for m=2 trucation
!********************
 iqs=0 !given qs
!*******

!Allocating memory
 u_c=0.0D+00
 v_c=0.0D+00
 h_c=0.0D+00
 u_d=0.0D+00
 v_d=0.0D+00
 h_d=0.0D+00
 ub_c=0.0D+00
 vb_c=0.0D+00
 ub_d=0.0D+00
 vb_d=0.0D+00
 w_d=0.0D+00
 w_c=0.0D+00
 q=0.0D+00
 div=0.0D+00
 pr=0.0D+00
 div_f=0.0D+00
 div_b=0.0D+00
 div_q=0.0D+00
 divb_q=0.0D+00
 a_c=0.0D+00
 a_d=0.0D+00
 f_c=0.0D+00
 g_c=0.0D+00
 f_d=0.0D+00
 g_d=0.0D+00
!*****************
 
 qs=0.0D+00
 open(1,file='qs_new2.dat',form='unformatted',access='stream')
 do i=1,40
   do j=1,90
     read(1) tmp
     if(iqs.eq.1)then
      qs(j,i)=real(tmp,kind=8)
    end if
   end do
 end do
 
 close(1)
 
!*****************************

!open files for output
 open(11,file='z4.dat',form='unformatted',access='stream',status='replace')
 open(22,file='u4.dat',form='unformatted',access='stream',status='replace')
 open(33,file='v4.dat',form='unformatted',access='stream',status='replace')
 open(44,file='q4.dat',form='unformatted',access='stream',status='replace')
 open(55,file='ub4.dat',form='unformatted',access='stream',status='replace')
 open(66,file='vb4.dat',form='unformatted',access='stream',status='replace')
 open(77,file='pr4.dat',form='unformatted',access='stream',status='replace')
 open(88,file='div4_f.dat',form='unformatted',access='stream',status='replace')
 open(99,file='div4_b.dat',form='unformatted',access='stream',status='replace')
 open(100,file='div4.dat',form='unformatted',access='stream',status='replace')
 open(101,file='div4_q.dat',form='unformatted',access='stream',status='replace')
 open(102,file='divb4_q.dat',form='unformatted',access='stream',status='replace')
 open(103,file='q4_tend.dat',form='unformatted',access='stream',status='replace')
 open(104,file='fc4.dat',form='unformatted',access='stream',status='replace')
 open(105,file='Bc4.dat',form='unformatted',access='stream',status='replace')
!******************************
 

 
 gamma=gamma0
 if(iwave.eq.1)then
  print*,hm,gamma0
 end if
 
 
 
!Initialization 
 if(iheat.eq.1)then
  call heating(q)
 end if
 
 
 
 if(iheat.eq.0)then
  call initial(h_d,u_d)
   !w_d=h_d*10
   !h_d=0.0
   !u_d=0.0
  call cisk(Ic,Bc,Bc2,Fc,qs,tao_coef)
 end if
 
 write(104) real(Fc,kind=4)
 write(105) real(Bc,kind=4)
!******************

!********************
!starting integration
 do t=0,nt
 
!give a stationary heating for 3 days to initialize
  if(iheat.eq.1)then
    if(iGill.eq.0)then
      if(t.gt.5*nd)then
        q=0.0D+00
      end if
  end if

  if(t.eq.5*nd+1)then
    if(id.eq.1)then
     iswitch=1
    else if(id.eq.2)then
     iwater=1
    else
     iwave=1
    endif
    if(iGill.eq.0)then
    call cisk(Ic,Bc,Bc2,Fc,qs,tao_coef)
    end if
  endif
  endif
  
 if(iboundary.eq.1)then
  call divb(h_d,div)
 endif
 
 if(ismoothb.eq.1)then
   call smooth(div,nx,ny,0.5D+00)
   call smooth(div,nx,ny,-0.5D+00)
 end if
 	
 	call grid_trans(u_d,v_d,uc,vc)	
 	call grid_trans(ub_d,vb_d,ubc,vbc)
 
 	
 	if(iwater.eq.1)then
!   call w_c_adv(u_d,v_d,Ic,f_c,g_c)
 	 call w_c_grid(w_c,w_d,uc,vc,ubc,vbc,div,Ic,Bc,Bc2,Fc,h_d,a_c,f_c,g_c,tao_coef)
 	 call diffh_c_grid(w_c,df2) 
  end if
  
  if(iwave.eq.1)then
    
    if(ia.eq.1)then
      call transform(w_d,a_tmp)
      call a_c_grid(a_tmp,a_c)
    else
      call a_c_grid(w_d,a_c)
    end if
    
!    call w_c_adv(u_d,v_d,Ic,f_c,g_c)
    call w_c_grid(w_c,w_d,uc,vc,ubc,vbc,div,Ic,Bc,Bc2,Fc,h_d,a_c,f_c,g_c,tao_coef)
    call diffh_c_grid(w_c,df2) 
  end if
  
  call h_c_grid(h_c,h_d,uc,vc,ubc,vbc,div,w_d,a_c,q,Ic,Bc,tao_coef)
 	call diffh_c_grid(h_c,df)
  
  !if(iswitch.eq.1)then
    call smooth(h_c,nx,ny,0.5D+00)
    call smooth(h_c,nx,ny,-0.5D+00)
  !end if
  
 	call u_c_grid(u_c,uc,v_d,h_c)
 	call v_c_grid(v_c,vc,u_d,h_c)
 	
 	if(iboundary.eq.0)then
 	 call ub_c_grid(ub_c,ubc,vb_d,h_c)
 	 call vb_c_grid(vb_c,vbc,ub_d,h_c)
  endif
  
  
  
 	call diffu_c_grid(u_c,df)
 	call diffv_c_grid(v_c,df)
  call diffu_c_grid(ub_c,df3)
 	call diffv_c_grid(vb_c,df3)
 
  
 !if(mod(t,6).eq.0.0.and.iwater.eq.1.and.t.ne.0)then
   
 if(ismooth.eq.1)then	
  if(iswitch.eq.1)then
 	  call smooth(u_c,nx,ny,0.5D+00)
 	  call smooth(v_c,nx,ny+1,0.5D+00)
 	  call smooth(u_c,nx,ny,-0.5D+00)
 	  call smooth(v_c,nx,ny+1,-0.5D+00)
  else
 	 ! call smooth(h_c,nx,ny,0.5D+00)
 	  call smooth(u_c,nx,ny,0.5D+00)
 	  call smooth(v_c,nx,ny+1,0.5D+00)
 	 ! call smooth(h_c,nx,ny,-0.5D+00)
 	  call smooth(u_c,nx,ny,-0.5D+00)
 	  call smooth(v_c,nx,ny+1,-0.5D+00)
  end if
 endif
 
 if(ismoothb.eq.1)then
 	call smooth(ub_c,nx,ny,0.5D+00)
 	call smooth(vb_c,nx,ny+1,0.5D+00)
 	call smooth(ub_c,nx,ny,-0.5D+00)
 	call smooth(vb_c,nx,ny+1,-0.5D+00)
 endif
 	
 if(ismoothw.eq.1)then
 	if(iwater.eq.1)then
 	 call smooth(w_c,nx,ny,0.5D+00)
 	 call smooth(w_c,nx,ny,-0.5D+00)
 	endif 
 endif
 
 !endif
 
 if(iboundary.eq.1)then
 		call divb(h_c,div)
 endif
 	
 if(ismoothb.eq.1)then
   call smooth(div,nx,ny,0.5D+00)
   call smooth(div,nx,ny,-0.5D+00)
 end if
 
 	
 	if(iwater.eq.1)then
!   call w_d_adv(u_c,v_c,Ic,f_d,g_d)
 	 call w_d_grid(w_d,u_c,v_c,ub_c,vb_c,div,div_q,divb_q,w_tend,Ic,Bc,Bc2,Fc,h_c,w_c,a_d,f_d,g_d,tao_coef)
 	 call diffh_d_grid(w_d,df2)
 	endif
  
  if(iwave.eq.1)then
    
    if(ia.eq.1)then
      call transform(w_c,a_tmp)
      call a_d_grid(a_tmp,a_d)
    else
      call a_d_grid(w_c,a_d)
    end if
    
!    call w_d_adv(u_c,v_c,Ic,f_d,g_d)
 	  call w_d_grid(w_d,u_c,v_c,ub_c,vb_c,div,div_q,divb_q,w_tend,Ic,Bc,Bc2,Fc,h_c,w_c,a_d,f_d,g_d,tao_coef)
 	  call diffh_d_grid(w_d,df2)
  endif
  
  call h_d_grid(h_d,h_c,u_c,v_c,ub_c,vb_c,div,w_c,a_d,q,pr,div_f,div_b,Ic,Bc,tao_coef)
 	call diffh_d_grid(h_d,df)
  
  !if(iswitch.eq.1)then
    call smooth(h_d,nx,ny,0.5D+00)
    call smooth(h_d,nx,ny,-0.5D+00)
  !end if
  
 	call h_trans(h_d,h)
 	call u_d_grid(u_d,v_c,h)
 	call v_d_grid(v_d,u_c,h)
 	
 	if(iboundary.eq.0)then
   call ub_d_grid(ub_d,vb_c,h)
   call vb_d_grid(vb_d,ub_c,h)
  endif
  
 	call diffu_d_grid(u_d,df)
 	call diffv_d_grid(v_d,df)
  call diffu_d_grid(ub_d,df3)
 	call diffv_d_grid(vb_d,df3)
  

 !if(mod(t,6).eq.0.0.and.iwater.eq.1.and.t.ne.0)then
   
 if(ismooth.eq.1)then	
   
  if(iswitch.eq.1)then
 	  call smooth(u_d,nx,ny+1,0.5D+00)
 	  call smooth(v_d,nx,ny,0.5D+00)
 	  call smooth(u_d,nx,ny+1,-0.5D+00)
 	  call smooth(v_d,nx,ny,-0.5D+00)
  else
  !  call smooth(h_d,nx,ny,0.5D+00)
 	  call smooth(u_d,nx,ny+1,0.5D+00)
 	  call smooth(v_d,nx,ny,0.5D+00)
 	!  call smooth(h_d,nx,ny,-0.5D+00)
 	  call smooth(u_d,nx,ny+1,-0.5D+00)
 	  call smooth(v_d,nx,ny,-0.5D+00)
  end if
 endif
 
 if(ismoothb.eq.1)then
 	call smooth(ub_d,nx,ny+1,0.5D+00)
 	call smooth(vb_d,nx,ny,0.5D+00)
 	call smooth(ub_d,nx,ny+1,-0.5D+00)
 	call smooth(vb_d,nx,ny,-0.5D+00)
 endif
 
 if(ismoothw.eq.1)then
 	if(iwater.eq.1)then
 	 call smooth(w_d,nx,ny,0.5D+00)
 	 call smooth(w_d,nx,ny,-0.5D+00)
 	endif
 endif
 
 !endif
 
 if(iboundary.eq.0)then 
  call divb(h_d,div)
 end if

 
 	if(mod(t,nd).eq.0)then
 		call uv_trans(u_d,v_d,u,v)
 		call uv_trans(ub_d,vb_d,ub,vb)
 		print*,"day",icount
 		write(11) real(h_d(1:nx,1:ny),kind=4)		
 		write(22) real(u(1:nx,1:ny),kind=4)
 		write(33) real(v(1:nx,1:ny),kind=4)
 		write(44) real(w_d(1:nx,1:ny),kind=4)
 		write(55) real(ub(1:nx,1:ny),kind=4)
 		write(66) real(vb(1:nx,1:ny),kind=4)
 	  write(77) real(pr(:,:),kind=4)
    write(88) real(div_f(1:nx,1:ny),kind=4)
 	  write(99) real(div_b(:,:),kind=4)
 	  write(100) real(div,kind=4)
 	  write(101) real(div_q,kind=4)
    write(102) real(divb_q,kind=4)
 	  write(103) real(w_tend,kind=4)
 		icount=icount+1
 	endif
 end do
!*****************************
 
 close(11)
 close(22)
 close(33) 
 close(44)
 close(55)
 close(66)
 close(77)
 close(88)
 close(99)
 close(100)
 close(101)
 close(102)
 close(103)
 close(104)
 close(105)

!end of program
 
 contains
  
 	subroutine cisk(Ic,Bc,Bc2,Fc,qs,tao_coef)
 	 implicit none
 	 real(kind=8) Ic(:,:),Bc(:,:),Fc(:,:),q3(nx,ny),q1(nx,ny),qe(nx,ny),qs(nx,ny),m,sst,theta,lon,pp0,pp2,ppe,pps
 	 integer i,j
   real(kind=8) pss,ew,qss,tao_coef(nx,ny),Bc2(:,:),x_tmp
 	 
 	 pp0=p0/ps
 	 pp2=p2/ps
 	 ppe=pe/ps
 	 pps=ps/ps
   
   pss=1013.25D+00
   
 	 m=3.454545D+00
 	 
 	 do j=1,ny
 	 	theta=-mlat+dtheta/2.0+(j-1)*dtheta
    
    do i=1,nx
      
      sst=sstc
      
      lon=(i-1)*dlambda+dlambda/2.0
      
      
      
      if(ilon.eq.1.or.iadv_x.eq.1)then
        
        
        if(lon.le.180.0.and.lon.gt.60)then
          !sst=sst*(0.965+0.035*((lon-60)/90.0))
          !sst=sstc
          
          !sst=29.2
          !sst=29.1
          sst=28.95
          !sst=28.88
          
          
        else 
          if(lon.gt.180.and.lon.lt.280)then
            !sst=sst*(0.75+0.25*(1.0-(lon-150.0)/210.0))
            !sst=(sstc-0.5)*(1.0-0.1*(lon-180.0)/180.0)
            
            !sst=29.2-12*(lon-120.0)/160.0
            !sst=28.88-12*(lon-180.0)/100.0
            sst=28.95-12*(lon-180.0)/100.0
            !sst=29.1-12*(lon-150.0)/130.0
            !sst=29.1-12*(lon-120.0)/160.0
            
          else if(lon.ge.280.and.lon.lt.360)then
            
            !sst=17.2+48/7.0*(lon-280.0)/80.0
            !sst=16.88+48/7.0*(lon-280.0)/80.0
            sst=16.95+48/7.0*(lon-280.0)/80.0
            !sst=17.1+48/7.0*(lon-280.0)/80.0
            else
            !sst=sst*0.75+sst*0.215*lon/60.0
            !sst=sst*0.9+sst*0.05*(1+60.0/160.0)*lon/60.0
            !sst=(sstc-0.5)*(0.9+0.1*lon/60)
            
            !sst=17.2+48/7.0+36/7.0*(lon-0.0)/60.0
            !sst=16.88+48/7.0+36/7.0*(lon-0.0)/60.0
            sst=16.95+48/7.0+36/7.0*(lon-0.0)/60.0
            !sst=17.1+48/7.0+36/7.0*(lon-0.0)/60.0
          end if  
          
          
        end if
        
        !sst=23.5+6*sin(2*pi*lon/360.0)
        
        !sst=27.0+2.5*cos(pi*(lon-180.0)/180.0)
        
        !if(lon.gt.60.and.lon.lt.180)then
        !  sst=sst-0.5*cos((lon-120)*pi/30)
        !end if
          
        !sst=sst+0.25*sin((lon-150)/180.0*pi)
        
        !=====================
          !add SST anomalies
      
          x_tmp=(lon-200)/30
          
          
          if(abs(lon-200).lt.30)then
          
            !if(abs(theta-0.0).lt.10)then
             ! sst=sst+1.0*(1.0D+00-x_tmp**2)
         !   end if
          endif
          !==================
      end if
      
      !sst=sst*cos(pi*(theta+5.0)/120.0D+00)
      
      if(ilat.eq.1.or.iadv_y.eq.1)then
        sst=sst*exp(-((theta+0.0)/18.0D+00)**2/4.0D+00)
        
      end if
      
! 	 	  if(ilat.eq.1.and.iadv_x.eq.0)then
! 	 		  sst=sstc*exp(-(theta/25.0D+00)**2/4.0D+00)
!      else if(ilat.eq.1.and.iadv_x.eq.1)then
!        if(lon.le.180.0)then
!          sst=sstc*(0.92+0.08*(lon/180.0))*exp(-(theta/25.0D+00)**2/4.0D+00)
!        else
!          sst=sstc*(0.92+0.08*(2.0-lon/180.0))*exp(-(theta/25.0D+00)**2/4.0D+00)
!        end if
        !sst=sstc*(0.92+0.08*cos((lon-180.0)*pi/360.0))*exp(-(theta/25.0D+00)**2/4.0D+00)
!      else if(iadv_x.eq.1.and.iadv_y.eq.0)then
        !sst=sstc*(0.88+0.12*cos((lon-180.0)*pi/360.0))
!        if(lon.le.180.0)then
!          sst=sstc*(0.92+0.08*(lon/180.0))
!        else
!          sst=sstc*(0.92+0.08*(2.0-lon/180.0))
!        end if
!      else if(iadv_x.eq.1.and.iadv_y.eq.1)then
        !sst=sstc*(0.92+0.08*cos((lon-180.0)*pi/360.0))*exp(-(theta/25.0D+00)**2/4.0D+00)
!        if(lon.le.180.0)then
!          sst=sstc*(0.92+0.08*(lon/180.0))*exp(-(theta/25.0D+00)**2/4.0D+00)
!        else
!          sst=sstc*(0.92+0.08*(2.0-lon/180.0))*exp(-(theta/25.0D+00)**2/4.0D+00)
!        end if
!      else if(iadv_y.eq.1.and.iadv_x.eq.0)then
!        sst=sstc*exp(-(theta/25.0D+00)**2/4.0D+00)
!      else if(ilon.eq.1)then
        !sst=sstc*(0.88+0.12*cos((lon-180.0)*pi/360.0))
!        if(lon.le.180.0)then
!          sst=sstc*(0.92+0.08*(lon/180.0))
!        else
!          sst=sstc*(0.92+0.08*(2.0-lon/180.0))
!        end if
! 	 	  else

 	 	  
      if(iqs.ne.1)then
 	 	    qs(i,j)=(0.94D+00*sst-7.64D+00)*1.0D-3
        ew = 6.1121*(1.0007+3.46D-6*pss)*exp((17.502*sst)/(240.97+sst))
        qss=0.62197*(ew/(pss-0.378*ew))
      end if
      
      !qs(i,j)=(0.972D+00*sst-8.92D+00)*1.0D-3
 	 	  qe(i,j)=qs(i,j)*(pps**m-ppe**m)/(m*(pps-ppe))
 	 	  q3(i,j)=qs(i,j)*(ppe**m-pp2**m)/(m*(ppe-pp2))
 	 	  q1(i,j)=qs(i,j)*(pp2**m-pp0**m)/(m*(pp2-pp0))
      
      
      !tao_coef(i,j)=qs(i,j)*(pps**m-pp0**m)/(m*g)/(12.0*3600.0*4)*ps*exp(-((theta+0.0)/15.0D+00)**2*1.5D+00)
      tao_coef(i,j)=exp(-((theta+0.0)/10.0D+00)**2*1.0D+00)
      !qe(i,j)=qs(i,j)*((pe+ps)/2.0/ps)**(m-1.0D+00)
 	 	  !q3(i,j)=qs(i,j)*(p3/ps)**(m-1.0D+00)
      !q1(i,j)=qs(i,j)*(p1/ps)**(m-1.0D+00)
 	 	
 	 	  if(iswitch.eq.1)then
 	 	    Ic(i,j)=(q3(i,j))*qc
 	 	    Bc(i,j)=(qe(i,j))*qc
 	    endif
 	  
 	    if(iwater.eq.1.or.iwave.eq.1)then
 	 	    Ic(i,j)=(q3(i,j)-q1(i,j)*1)*dp/g
 	 	    Bc(i,j)=(qe(i,j)-q1(i,j)*1)*dp/g
        Bc2(i,j)=(qe(i,j)-q1(i,j)*0)*dp/g
        !Fc(i,j)=(qss-qs(i,j))*Ce*Rou_s
        Fc(i,j)=sst
 	    endif
      
    end do
 	 end do
   
   
   if(inonlinear.eq.1)then  
    where(Fc.lt.0.0D+00)
     Fc=0.0D+00
    endwhere
  end if
  
   if(iswitch.eq.1)then
 	  print*,Ic(1,ny/2)/h0,Bc(1,ny/2)/h0
   else if(iwater.eq.1)then
    print*,Ic(1,ny/2),Bc(1,ny/2)
    !print*,Ic(1,:)
    print*,Ic(1,ny/2)/d0/dp*g,Bc(1,ny/2)/d0/dp*g
    print*,Fc(1,ny/2)!/Ce/Rou_s
    
    print*,tao_coef(38,ny/2)
   else if(iwave.eq.1)then
    print*,q3(1,ny/2)/d0,qe(1,ny/2)/d0
   endif
 	end subroutine cisk
 	
	subroutine heating(q)
	 implicit none
	 real(kind=8) q(:,:),latc,lonc,latw,lonw,lat,lon
	 integer i,j
	 latc=0.0
	 lonc=180.0
	 lonw=15.0
	 latw=15.0
	 
	 do j=1,ny
	 	lat=-mlat+dtheta/2.0+(j-1)*dtheta
	 	do i=1,nx
	 		lon=dlambda/2.0+(i-1)*dlambda
	 		if(abs(lon-lonc).lt.lonw)then
	 			q(i,j)=-10.0D+00*cos((lon-lonc)*pi/2.0/lonw)*exp(-((lat-latc)/latw)**2)/(24.0*3600.0)
        !q(i,j)=-10.0D+00*cos((lon-lonc)*pi*2.0/lonc)*exp(-((lat-latc)/latw)**2)/(24.0*3600.0)
	 		endif
	  end do
	 end do
	
	end subroutine heating
	
	subroutine initial(h_d,u_d)
	 implicit none
	 real(kind=8) h_d(:,:),latc,lonc,latw,lonw,lat,lon,u_d(:,:),c0,y
	 integer i,j
	 latc=0.0
	 lonc=60.0
	 lonw=90.0
	 latw=15.0
	 c0=sqrt(h0*g)
	 !c0=25
	 
	 do j=1,ny
	 	lat=-mlat+dtheta/2.0+(j-1)*dtheta
	 	y=lat*pi/180.0*r
	 	do i=1,nx
	 		lon=dlambda/2.0+(i-1)*dlambda
      if(inonlinear.eq.1)then
	 		  if(abs(lon-lonc).lt.lonw)then
	 			  h_d(i,j)=-5.0D+00*cos((lon-lonc)*pi/2.0/lonw)*exp(-beta*y**2/2.0/c0)
          !h_d(i,j)=-1.0D+00*sin((lon-lonc)*pi/lonw)*exp(-beta*y**2/2.0/c0)
        endif
      else
        !h_d(i,j)=-1.0D+00*cos((lon-180.0)*pi*nk/180.0)*exp(-beta*y**2/2.0/c0)
        if(abs(lon-lonc).lt.lonw)then
	 			  h_d(i,j)=-1.0D+00*cos((lon-lonc)*pi/2.0/lonw)*exp(-beta*y**2/2.0/c0)
        endif
      end if
	  end do
	 end do
	 
	 do j=2,ny
	 	u_d(:,j)=(h_d(:,j)+h_d(:,j-1))/2.0D+00
	 end do
	 
	 u_d(:,1)=h_d(:,1)/2.0
	 u_d(:,ny+1)=h_d(:,ny)/2.0
	 
	 u_d=u_d*g/c0
	
	end subroutine initial
	
  subroutine grid_trans(u_d,v_d,uc,vc)
   real(kind=8) u_d(:,:),v_d(:,:),u1(nx,ny+1),v1(nx,ny+1),uc(:,:),vc(:,:)
   integer i,j
   
   do i=1,nx
   	if(i.eq.1)then
   		u1(i,:)=(u_d(i,:)+u_d(nx,:))/2.0
   	else
   		u1(i,:)=(u_d(i,:)+u_d(i-1,:))/2.0
   	endif
   end do
   
   do j=2,ny
  
   		v1(:,j)=(v_d(:,j)+v_d(:,j-1))/2.0
   	
   end do
   v1(:,1)=0.0D+00
   v1(:,ny+1)=0.0D+00
   	
   do j=1,ny
   	uc(:,j)=(u1(:,j)+u1(:,j+1))/2.0
   end do
   
   do i=1,nx
   	if(i.ne.nx)then
   		vc(i,:)=(v1(i,:)+v1(i+1,:))/2.0
   	else
   		vc(i,:)=(v1(i,:)+v1(1,:))/2.0
   	endif
   end do
   
   
   
  end subroutine grid_trans
  
  
  subroutine h_trans(h_d,h)
   implicit none
   real(kind=8) h_d(:,:),h(:,:),h_temp(nx,ny)
   integer i,j
   
   do i=1,nx
   	if(i.ne.1)then
   	 h_temp(i,:)=(h_d(i,:)+h_d(i-1,:))/2.0
   	else
   	 h_temp(i,:)=(h_d(i,:)+h_d(nx,:))/2.0
    endif
   end do
   
   do j=2,ny
   	h(:,j)=(h_temp(:,j)+h_temp(:,j-1))/2.0
   end do
    h(:,1)=h_temp(:,1)/2.0D+00
    h(:,ny+1)=h_temp(:,ny)/2.0D+00
  end subroutine h_trans
  

  
  subroutine h_c_grid(h_c,h_d,uc,vc,ubc,vbc,div,w_d,a_c,q,Ic,Bc,tao_coef)
   implicit none
   real(kind=8) h_c(:,:),h_d(:,:),uc(:,:),vc(:,:),q(:,:),theta,dx,dy,theta1,theta2,tmp1,tmp2,tmp3
   real(kind=8) ubc(:,:),vbc(:,:),tmp4,tmp5,tmp6,tmp7,tmp(nx,ny),a_c(:,:),tmp8,pr_ratio
   real(kind=8) Ic(:,:),Bc(:,:),w_d(:,:),div(:,:),tao_coef(:,:)
   integer i,j
   
   tmp=0.0D+00
   
   dy=r*dtheta*pi/180.0
   do j=1,ny
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	theta1=-mlat+(j-1)*dtheta
   	theta2=-mlat+j*dtheta
   	
   	
   	do i=1,nx
   		if(i.ne.nx)then
  			tmp1=(uc(i+1,j)-uc(i,j))/dx
  			tmp2=(ubc(i+1,j)-ubc(i,j))/dx
  		else
  			tmp1=(uc(1,j)-uc(i,j))/dx
  			tmp2=(ubc(1,j)-ubc(i,j))/dx
  		endif
  		
  		tmp3=(vc(i,j+1)*cos(theta2*pi/180.0)-vc(i,j)*cos(theta1*pi/180.0)) &
  				/dy/cos(theta*pi/180.0) 
  				
  				
  		tmp4=(vbc(i,j+1)*cos(theta2*pi/180.0)-vbc(i,j)*cos(theta1*pi/180.0)) &
  				/dy/cos(theta*pi/180.0) 
  				
  		tmp5=h_d(i,j)-(dt/2.0)*nu1*h_d(i,j)+(dt/2.0)*q(i,j)
  		  		
  		
  		
  	  if(iboundary.eq.0) then
  		 tmp(i,j)=-(dt/2.0)*h0*tmp1-(dt/2.0)*h0*d*tmp2*dd-(dt/2.0)*h0*tmp3-(dt/2.0)*h0*d*tmp4*dd+tmp5
  		else
  		 tmp(i,j)=-(dt/2.0)*h0*tmp1-(dt/2.0)*h0*tmp3-(dt/2.0)*h0*d*div(i,j)+tmp5
  	  endif
  		
  		if(iswitch.eq.1)then
  			if(iboundary.eq.0)then
  			 tmp6=Ic(i,j)*(tmp1+tmp3)+Bc(i,j)*d*(tmp2+tmp4)
  			else
  			 tmp6=Ic(i,j)*(tmp1+tmp3)+Bc(i,j)*d*div(i,j)
  			endif
  			
  			if(inonlinear.eq.1)then
  			if(tmp6.lt.0.0D+00)then
  				tmp(i,j)=tmp(i,j)+tmp6*(dt/2.0)
  		  endif
  		  else
  		  	tmp(i,j)=tmp(i,j)+tmp6*(dt/2.0)
  		  endif
  		endif
  		
  		if(iwater.eq.1)then
  			tmp7=(w_d(i,j)-qm)*alpha1-alpha*h_d(i,j)
        
        tmp7=tmp7*d2*tao_coef(i,j)
        
        !pr_ratio=abs(tmp7)/tao_coef(i,j)
        !==========================
        !scheme 1
        !if(pr_ratio.le.rl)then
        !else if(pr_ratio.gt.rl.and.pr_ratio.le.rh)then
        !  tmp7=sign(1.0D+00,tmp7) &
        !  & *((1.0D+00-(pr_ratio-rl))*(pr_ratio-rl)*r_damp2*tao_coef(i,j)+tao_coef(i,j)*rl)
        !else
        !  tmp7=sign(1.0D+00,tmp7) &
        !  & *((1.0D+00-(rh-rl))*(rh-rl)*r_damp2*tao_coef(i,j)+tao_coef(i,j)*rl)
        !end if
       !===========================
       !scheme 2
       ! if(pr_ratio.le.rl)then
        !do nothing
        
       ! else
       !   tmp7=(tao_coef(i,j)*0.1+tao_coef(i,j)*(pr_ratio-0.1) &
       !   & *exp(-r_damp*(pr_ratio-0.1)))*sign(1.0D+00,tmp7) 
       ! end if
       !===========================
       !scheme 3
        !  tmp7=tmp7*exp(-((theta+0.0)/10.0D+00)**2*1.5D+00)
        
       !===========================
  			
  			if(inonlinear.eq.1)then
  			if(tmp7.gt.0.0D+00)then
  				tmp(i,j)=tmp(i,j)-(dt/2.0)*tmp7*d1
          if(iradiative.eq.1)then
            tmp(i,j)=tmp(i,j)-epsilon*tmp7*d1*(dt/2.0)
          end if
  		  endif
  		  else
          !if(abs(theta).lt.9.0)then
          
          !tmp8=10.0*exp(-theta*theta/60.0)/3600/24/9.8/1000*40000.0
          
          !if((tmp7+tmp8).gt.0.0D+00)then
  		  	tmp(i,j)=tmp(i,j)-(dt/2.0)*tmp7*d1
          if(iradiative.eq.1)then
            tmp(i,j)=tmp(i,j)-epsilon*tmp7*d1*(dt/2.0)
          end if
          
          end if
          !endif
        
  		endif
      
      if(iwave.eq.1)then
        tmp7=hm*a_c(i,j)
  			
  			if(inonlinear.eq.1)then
  			  if(tmp7.gt.0.0D+00)then
  				  tmp(i,j)=tmp(i,j)-(dt/2.0)*tmp7*d1
  		    endif
  		  else
          !if(abs(theta).lt.9.0)then
  		  	tmp(i,j)=tmp(i,j)-(dt/2.0)*tmp7*d1
          !end if
  		  endif
      endif
  		
  	end do 	
	 end do
   h_c=tmp
  end subroutine h_c_grid
  
  subroutine h_d_grid(h_d,h_c,u_c,v_c,ub_c,vb_c,div,w_c,a_d,q,pr,div_f,div_b,Ic,Bc,tao_coef)
   implicit none
   real(kind=8) h_d(:,:),u_c(:,:),v_c(:,:),q(:,:),theta,dx,dy,theta1,theta2,tmp1,tmp2,tmp3
   real(kind=8) ub_c(:,:),vb_c(:,:),tmp4,tmp5,tmp6,tmp7,tmp(nx,ny),pr(:,:),tmp8,pr_ratio
   real(kind=8) Ic(:,:),Bc(:,:),w_c(:,:),h_c(:,:),div(:,:),div_f(:,:),div_b(:,:),a_d(:,:),tao_coef(:,:)
   integer i,j
   
   tmp=0.0D+00
   
   dy=r*dtheta*pi/180.0
   do j=1,ny
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	theta1=-mlat+(j-1)*dtheta
   	theta2=-mlat+j*dtheta
   	
   	do i=1,nx
   		if(i.ne.nx)then
  			tmp1=(u_c(i+1,j)-u_c(i,j))/dx
  			tmp2=(ub_c(i+1,j)-ub_c(i,j))/dx
  		else
  			tmp1=(u_c(1,j)-u_c(i,j))/dx
  			tmp2=(ub_c(1,j)-ub_c(i,j))/dx
  		endif
  		
  		tmp3=(v_c(i,j+1)*cos(theta2*pi/180.0)-v_c(i,j)*cos(theta1*pi/180.0)) &
  			  /dy/cos(theta*pi/180.0) 
  				
  				
  		tmp4=(vb_c(i,j+1)*cos(theta2*pi/180.0)-vb_c(i,j)*cos(theta1*pi/180.0)) &
  			  /dy/cos(theta*pi/180.0)
  		
  		tmp5=h_d(i,j)-dt*nu1*h_d(i,j)+dt*q(i,j)
  		
  		
  		if(iboundary.eq.0)then
  		 tmp(i,j)=-dt*h0*(tmp1+tmp3)-dt*h0*d*(tmp2+tmp4)*dd+tmp5
  		else
  		 tmp(i,j)=-dt*h0*tmp1-dt*h0*tmp3-dt*h0*d*div(i,j)+tmp5
  	  endif
  		
  		div_f(i,j)=tmp1+tmp3
  		div_b(i,j)=tmp2+tmp4
  		
  		if(iswitch.eq.1)then
  			if(iboundary.eq.0)then
  			 tmp6=Ic(i,j)*(tmp1+tmp3)+Bc(i,j)*d*(tmp2+tmp4)
  			else
  			 tmp6=Ic(i,j)*(tmp1+tmp3)+Bc(i,j)*d*div(i,j)
  		  endif 
  		  
  		  pr(i,j)=tmp6/qc*b*(-1.0D+00)*dp/g
  		  
  		  if(inonlinear.eq.1)then
  			 if(tmp6.lt.0.0D+00)then
  			  tmp(i,j)=tmp(i,j)+tmp6*dt
  		   endif
  		  else
  		  	tmp(i,j)=tmp(i,j)+tmp6*dt
  		  endif
  		endif
  		
  		if(iwater.eq.1)then
  			tmp7=(w_c(i,j)-qm)*alpha1-alpha*h_c(i,j)
  			tmp7=tmp7*d2*tao_coef(i,j)
        
        
        !pr_ratio=abs(tmp7)/tao_coef(i,j)
        
        !==========================
        !scheme 1
        !if(pr_ratio.le.rl)then
        !else if(pr_ratio.gt.rl.and.pr_ratio.le.rh)then
        !  tmp7=sign(1.0D+00,tmp7) &
        !  & *((1.0D+00-(pr_ratio-rl))*(pr_ratio-rl)*r_damp2*tao_coef(i,j)+tao_coef(i,j)*rl)
        !else
        !  tmp7=sign(1.0D+00,tmp7) &
        !  & *((1.0D+00-(rh-rl))*(rh-rl)*r_damp2*tao_coef(i,j)+tao_coef(i,j)*rl)
        !end if
       !===========================
       !scheme 2
       ! if(pr_ratio.le.rl)then
        !do nothing
        
       ! else
       !   tmp7=(tao_coef(i,j)*0.1+tao_coef(i,j)*(pr_ratio-0.1) &
       !   & *exp(-r_damp*(pr_ratio-0.1)))*sign(1.0D+00,tmp7) 
       ! end if
        !===========================
        !scheme 3
        !  tmp7=tmp7*exp(-((theta+0.0)/10.0D+00)**2*1.5D+00)
        
        !===========================
        
  			if(inonlinear.eq.1)then
  			 if(tmp7.gt.0.0D+00)then
  				tmp(i,j)=tmp(i,j)-dt*tmp7*d1
          if(iradiative.eq.1)then
            tmp(i,j)=tmp(i,j)-epsilon*tmp7*d1*dt
          end if
  		   endif
  		  else
          !if(abs(theta).lt.9.0)then
          
          !tmp8=10.0*exp(-theta*theta/60.0)/3600/24/9.8/1000*40000.0
          
          !if((tmp7+tmp8).gt.0.0D+00)then
  		  	tmp(i,j)=tmp(i,j)-dt*tmp7*d1
          if(iradiative.eq.1)then
          tmp(i,j)=tmp(i,j)-epsilon*tmp7*d1*dt
          end if
          !end if
  		  endif
        
        
        
  		  
  		  pr(i,j)=tmp7
  		endif
      
      if(iwave.eq.1)then
  			tmp7=hm*a_d(i,j)
  			
  			if(inonlinear.eq.1)then
  			 if(tmp7.gt.0.0D+00)then
  				tmp(i,j)=tmp(i,j)-dt*tmp7*d1
  		   endif
  		  else
          !if(abs(theta).lt.9.0)then
  		  	tmp(i,j)=tmp(i,j)-dt*tmp7*d1
          !end if
  		  endif
  		  
  		  pr(i,j)=tmp7/hm
      endif
  		
  		
  	end do  	 	
	 end do
   h_d(:,:)=tmp(:,:)
   
   if(inonlinear.eq.1)then
     
    !pr=pr/maxval(pr)
    
    where(pr.lt.0.0D+00)
     pr=0.0D+00
    endwhere
   end if
  end subroutine h_d_grid
  
   
  subroutine u_c_grid(u_c,uc,v_d,h_c)
   implicit none
   real(kind=8) u_c(:,:),uc(:,:),v_d(:,:),h_c(:,:),f,theta,dx,tmp,y
   integer i,j
   
   
   do j=1,ny
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	y=theta*r*pi/180.0
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	do i=1,nx
   		if(i.ne.1)then
   			tmp=uc(i,j)+(dt/2.0)*v_d(i,j)*f-(dt/2.0)*g*(h_c(i,j)-h_c(i-1,j))/dx-(dt/2.0)*nu*uc(i,j)
   		else
   			tmp=uc(i,j)+(dt/2.0)*v_d(i,j)*f-(dt/2.0)*g*(h_c(i,j)-h_c(nx,j))/dx-(dt/2.0)*nu*uc(i,j)
   	  endif
   	  u_c(i,j)=tmp
    end do
   end do
  end subroutine u_c_grid
  
  subroutine ub_c_grid(ub_c,ubc,vb_d,h_c)
   implicit none
   real(kind=8) ub_c(:,:),ubc(:,:),vb_d(:,:),h_c(:,:),f,theta,dx,tmp(nx,ny),y
   integer i,j
   
   
   do j=1,ny
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	y=theta*r*pi/180.0
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	do i=1,nx
   		if(i.ne.1)then
   			tmp(i,j)=ubc(i,j)+(dt/2.0)*vb_d(i,j)*f-(dt/2.0)*g*(h_c(i,j)-h_c(i-1,j))/dx-(dt/2.0)*ec*ubc(i,j)
   		else
   			tmp(i,j)=ubc(i,j)+(dt/2.0)*vb_d(i,j)*f-(dt/2.0)*g*(h_c(i,j)-h_c(nx,j))/dx-(dt/2.0)*ec*ubc(i,j)
   	  endif
    end do
   end do
   ub_c=tmp
  end subroutine ub_c_grid
    
  subroutine u_d_grid(u_d,v_c,h)
   implicit none
   real(kind=8) u_d(:,:),v_c(:,:),h(:,:),f,theta,dx,tmp,y
   integer i,j
   
   
   do j=1,ny+1
   	theta=-mlat+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	y=theta*r*pi/180.0
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	do i=1,nx
   	if(i.ne.nx)then
   			tmp=u_d(i,j)+dt*v_c(i,j)*f-dt*g*(h(i+1,j)-h(i,j))/dx-dt*nu*u_d(i,j)
   		else
   			tmp=u_d(i,j)+dt*v_c(i,j)*f-dt*g*(h(1,j)-h(i,j))/dx-dt*nu*u_d(i,j)
   	endif
   	 u_d(i,j)=tmp  
   	end do
   end do
  
  end subroutine u_d_grid

  subroutine ub_d_grid(ub_d,vb_c,h)
   implicit none
   real(kind=8) ub_d(:,:),vb_c(:,:),h(:,:),f,theta,dx,tmp(nx,ny+1),y
   integer i,j
   
   
   do j=1,ny+1
   	theta=-mlat+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	y=theta*r*pi/180.0
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	do i=1,nx
   	if(i.ne.nx)then
   			tmp(i,j)=ub_d(i,j)+dt*vb_c(i,j)*f-dt*g*(h(i+1,j)-h(i,j))/dx-dt*ec*ub_d(i,j)
   		else
   			tmp(i,j)=ub_d(i,j)+dt*vb_c(i,j)*f-dt*g*(h(1,j)-h(i,j))/dx-dt*ec*ub_d(i,j)
   	endif
   	 
   	end do
   end do
  	ub_d=tmp
  end subroutine ub_d_grid
  
  
  subroutine v_c_grid(v_c,vc,u_d,h_c)
   implicit none
   real(kind=8) v_c(:,:),vc(:,:),u_d(:,:),h_c(:,:),dy,theta,f,tmp(nx),y
   integer i,j
   
   v_c(:,1)=0.0D+00
   v_c(:,ny+1)=0.0D+00
   dy=r*dtheta*pi/180.0
   
   do j=2,ny
   	theta=-mlat+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	y=theta*r*pi/180.0
   	tmp(:)=vc(:,j)-(dt/2.0)*u_d(:,j)*f-(dt/2.0)*g*(h_c(:,j)-h_c(:,j-1))/dy-nu*vc(:,j)*(dt/2.0)
   	v_c(:,j)=tmp(:)
   end do
   
  end subroutine v_c_grid
  
  subroutine vb_c_grid(vb_c,vbc,ub_d,h_c)
   implicit none
   real(kind=8) vb_c(:,:),vbc(:,:),ub_d(:,:),h_c(:,:),dy,theta,f,tmp(nx,ny+1),y
   integer i,j
   
   vb_c(:,1)=0.0D+00
   vb_c(:,ny+1)=0.0D+00
   dy=r*dtheta*pi/180.0
   
   tmp=0.0D+00
   do j=2,ny
   	theta=-mlat+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	y=theta*r*pi/180.0
   	tmp(:,j)=vbc(:,j)-(dt/2.0)*ub_d(:,j)*f-(dt/2.0)*g*(h_c(:,j)-h_c(:,j-1))/dy-ec*vbc(:,j)*(dt/2.0)
   	
   end do
   vb_c(:,2:ny)=tmp(:,2:ny)
  end subroutine vb_c_grid
  
    
  subroutine v_d_grid(v_d,u_c,h)
   implicit none
   real(kind=8) v_d(:,:),u_c(:,:),h(:,:),dy,theta,f,tmp(nx,ny),y
   integer i,j
   
   v_d(:,1)=0.0D+00
   v_d(:,ny)=0.0D+00
   dy=r*dtheta*pi/180.0
   
   tmp=0.0D+00
   do j=2,ny-1
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	y=theta*r*pi/180.0
   	tmp(:,j)=v_d(:,j)-dt*u_c(:,j)*f-dt*g*(h(:,j+1)-h(:,j))/dy-nu*v_d(:,j)*dt
    
   end do
   v_d(:,2:ny-1)=tmp(:,2:ny-1)
  end subroutine v_d_grid
  
  subroutine vb_d_grid(vb_d,ub_c,h)
   implicit none
   real(kind=8) vb_d(:,:),ub_c(:,:),h(:,:),dy,theta,f,tmp(nx),y
   integer i,j
   
   vb_d(:,1)=0.0D+00
   vb_d(:,ny)=0.0D+00
   dy=r*dtheta*pi/180.0
   
   do j=2,ny-1
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	y=theta*r*pi/180.0
   	tmp(:)=vb_d(:,j)-dt*ub_c(:,j)*f-dt*g*(h(:,j+1)-h(:,j))/dy-ec*vb_d(:,j)*dt
    vb_d(:,j)=tmp(:)
   end do
  end subroutine vb_d_grid
  
  
  subroutine diffu_c_grid(u_c,df)
   implicit none 
   real(kind=8) u_c(:,:),dx,theta,f,tmp1,tmp2,dy,theta1,theta2,df,tmp(nx,ny)
   integer i,j,j1,j2
   
   tmp=0.0D+00
   dy=r*dtheta*pi/180.0
   do j=2,ny-1
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	
   	theta1=theta-dtheta/2.0
   	theta2=theta+dtheta/2.0
   	
   	j1=max0(j-1,1)
   	j2=max0(j+1,ny)
   	do i=1,nx
   	if(i.eq.1)then
   			tmp1=df*(u_c(i+1,j)+u_c(nx,j)-2.0D+00*u_c(i,j))/dx**2
   	elseif(i.eq.nx)then
   			tmp1=df*(u_c(1,j)+u_c(i-1,j)-2.0D+00*u_c(i,j))/dx**2
   	else
   			tmp1=df*(u_c(i+1,j)+u_c(i-1,j)-2.0D+00*u_c(i,j))/dx**2
   	endif
   	
   	if(j.eq.1)then
   		tmp2=df*((u_c(i,j+1)-u_c(i,j))*cos(theta2*pi/180.0)-(u_c(i,j)-0.0)*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	elseif(j.eq.ny)then
   		tmp2=df*((0.0-u_c(i,j))*cos(theta2*pi/180.0)-(u_c(i,j)-u_c(i,j-1))*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	else
   	 tmp2=df*((u_c(i,j+1)-u_c(i,j))*cos(theta2*pi/180.0)-(u_c(i,j)-u_c(i,j-1))*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	endif
   	 tmp(i,j)=u_c(i,j)+tmp1*dt/2.0+tmp2*dt/2.0
   	end do
   end do
   u_c(:,2:ny-1)=tmp(:,2:ny-1)
  end subroutine diffu_c_grid 
  
  subroutine diffu_d_grid(u_d,df)
   implicit none 
   real(kind=8) u_d(:,:),dx,theta,f,tmp1,tmp2,dy,theta1,theta2,df,tmp(nx,ny+1)
   integer i,j,j1,j2
   
   tmp=0.0D+00
   dy=r*dtheta*pi/180.0
   do j=2,ny
   	theta=-mlat+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	
   	theta1=theta-dtheta/2.0
   	theta2=theta+dtheta/2.0
   	
   	j1=max0(j-1,1)
   	j2=max0(j+1,ny+1)
   	do i=1,nx
   	if(i.eq.1)then
   			tmp1=df*(u_d(i+1,j)+u_d(nx,j)-2.0D+00*u_d(i,j))/dx**2
   	elseif(i.eq.nx)then
   			tmp1=df*(u_d(1,j)+u_d(i-1,j)-2.0D+00*u_d(i,j))/dx**2
   	else
   			tmp1=df*(u_d(i+1,j)+u_d(i-1,j)-2.0D+00*u_d(i,j))/dx**2
   	endif
   	
   	if(j.eq.1)then
   	 tmp2=df*((u_d(i,j+1)-u_d(i,j))*cos(theta2*pi/180.0)-(u_d(i,j)-0.0)*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	elseif(j.eq.ny+1)then
   	 tmp2=df*((0.0-u_d(i,j))*cos(theta2*pi/180.0)-(u_d(i,j)-u_d(i,j-1))*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	else
   	 tmp2=df*((u_d(i,j+1)-u_d(i,j))*cos(theta2*pi/180.0)-(u_d(i,j)-u_d(i,j-1))*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
    endif
   	 tmp(i,j)=u_d(i,j)+tmp1*dt+tmp2*dt
   	end do
   end do
   u_d(:,2:ny)=tmp(:,2:ny)
  end subroutine diffu_d_grid 
  
  subroutine diffv_c_grid(v_c,df)
   implicit none 
   real(kind=8) v_c(:,:),dx,theta,f,tmp1,tmp2,dy,theta1,theta2,df,tmp(nx,ny+1)
   integer i,j,j1,j2
   
   dy=r*dtheta*pi/180.0
   tmp=0.0D+00
   do j=2,ny
   	theta=-mlat+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	
   	theta1=theta-dtheta/2.0
   	theta2=theta+dtheta/2.0
   	
   	j1=max0(j-1,1)
   	j2=max0(j+1,ny+1)
   	do i=1,nx
   	if(i.eq.1)then
   			tmp1=df*(v_c(i+1,j)+v_c(nx,j)-2.0D+00*v_c(i,j))/dx**2
   	elseif(i.eq.nx)then
   			tmp1=df*(v_c(1,j)+v_c(i-1,j)-2.0D+00*v_c(i,j))/dx**2
   	else
   			tmp1=df*(v_c(i+1,j)+v_c(i-1,j)-2.0D+00*v_c(i,j))/dx**2
   	endif
   	
  
   	 tmp2=df*((v_c(i,j+1)-v_c(i,j))*cos(theta2*pi/180.0)-(v_c(i,j)-v_c(i,j-1))*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
    
    
   	 tmp(i,j)=v_c(i,j)+tmp1*dt/2.0+tmp2*dt/2.0
   	end do
   end do
   v_c(:,2:ny)=tmp(:,2:ny)
  end subroutine diffv_c_grid 
  
  subroutine diffv_d_grid(v_d,df)
   implicit none 
   real(kind=8) v_d(:,:),dx,theta,f,tmp1,tmp2,dy,theta1,theta2,df,tmp(nx,ny)
   integer i,j,j1,j2
   
   dy=r*dtheta*pi/180.0
   tmp=0.0D+00
   do j=2,ny-1
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	
   	theta1=theta-dtheta/2.0
   	theta2=theta+dtheta/2.0
   	
   	j1=max0(j-1,1)
   	j2=max0(j+1,ny)
   	do i=1,nx
   	if(i.eq.1)then
   			tmp1=df*(v_d(i+1,j)+v_d(nx,j)-2.0D+00*v_d(i,j))/dx**2
   	elseif(i.eq.nx)then
   			tmp1=df*(v_d(1,j)+v_d(i-1,j)-2.0D+00*v_d(i,j))/dx**2
   	else
   			tmp1=df*(v_d(i+1,j)+v_d(i-1,j)-2.0D+00*v_d(i,j))/dx**2
   	endif
   	
   	 tmp2=df*((v_d(i,j+1)-v_d(i,j))*cos(theta2*pi/180.0)-(v_d(i,j)-v_d(i,j-1))*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	 tmp(i,j)=v_d(i,j)+tmp1*dt+tmp2*dt
   	end do
   end do
   v_d(:,2:ny-1)=tmp(:,2:ny-1)
  end subroutine diffv_d_grid 
  
  subroutine diffh_c_grid(h_c,df)
   implicit none 
   real(kind=8) h_c(:,:),dx,theta,f,tmp1,tmp2,dy,theta1,theta2,df,tmp(nx,ny)
   integer i,j,j1,j2
   
   tmp=0.0D+00
   dy=r*dtheta*pi/180.0
   do j=2,ny-1
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	
   	theta1=theta-dtheta/2.0
   	theta2=theta+dtheta/2.0
   	
   	j1=max0(j-1,1)
   	j2=max0(j+1,ny)
   	do i=1,nx
   	if(i.eq.1)then
   			tmp1=df*(h_c(i+1,j)+h_c(nx,j)-2.0D+00*h_c(i,j))/dx**2
   	elseif(i.eq.nx)then
   			tmp1=df*(h_c(1,j)+h_c(i-1,j)-2.0D+00*h_c(i,j))/dx**2
   	else
   			tmp1=df*(h_c(i+1,j)+h_c(i-1,j)-2.0D+00*h_c(i,j))/dx**2
   	endif
   	
   	if(j.eq.1)then
   	 tmp2=df*((h_c(i,j+1)-h_c(i,j))*cos(theta2*pi/180.0)-(h_c(i,j)-0.0)*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	elseif(j.eq.ny)then
   	 tmp2=df*((0.0-h_c(i,j))*cos(theta2*pi/180.0)-(h_c(i,j)-h_c(i,j-1))*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	else
   	 tmp2=df*((h_c(i,j+1)-h_c(i,j))*cos(theta2*pi/180.0)-(h_c(i,j)-h_c(i,j-1))*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	endif
   	
   	 tmp(i,j)=h_c(i,j)+tmp1*dt/2.0+tmp2*dt/2.0
   	end do
   end do
   h_c(:,2:ny-1)=tmp(:,2:ny-1)
  end subroutine diffh_c_grid 
  
  subroutine diffh_d_grid(h_d,df)
   implicit none 
   real(kind=8) h_d(:,:),dx,theta,f,tmp1,tmp2,dy,theta1,theta2,df,tmp(nx,ny)
   integer i,j,j1,j2
   
   tmp=0.0D+00
   dy=r*dtheta*pi/180.0
   do j=2,ny-1
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	f=2.0*omega*sin(theta*pi/180.0)
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	
   	theta1=theta-dtheta/2.0
   	theta2=theta+dtheta/2.0
   	
   	j1=max0(j-1,1)
   	j2=max0(j+1,ny)
   	do i=1,nx
   	if(i.eq.1)then
   			tmp1=df*(h_d(i+1,j)+h_d(nx,j)-2.0D+00*h_d(i,j))/dx**2
   	elseif(i.eq.nx)then
   			tmp1=df*(h_d(1,j)+h_d(i-1,j)-2.0D+00*h_d(i,j))/dx**2
   	else
   			tmp1=df*(h_d(i+1,j)+h_d(i-1,j)-2.0D+00*h_d(i,j))/dx**2
   	endif
   	
   	if(j.eq.1)then
   	 tmp2=df*((h_d(i,j+1)-h_d(i,j))*cos(theta2*pi/180.0)-(h_d(i,j)-0.0)*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	elseif(j.eq.ny)then
   	 tmp2=df*((0.0-h_d(i,j))*cos(theta2*pi/180.0)-(h_d(i,j)-h_d(i,j-1))*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	else
   	 tmp2=df*((h_d(i,j+1)-h_d(i,j))*cos(theta2*pi/180.0)-(h_d(i,j)-h_d(i,j-1))*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	endif
   			   
   	 tmp(i,j)=h_d(i,j)+tmp1*dt+tmp2*dt
   	end do
   end do
   h_d(:,2:ny-1)=tmp(:,2:ny-1)
  end subroutine diffh_d_grid 
  
  subroutine smooth(h,nx,ny,s)
   implicit none
   real(kind=8) h(:,:),tmp(nx,ny)
   real(kind=8) s
   integer nx,ny,i,j
   
   tmp=0.0D+00
   do j=2,ny-1
   	do i=1,nx
   		if(i.eq.1)then
   		 tmp(i,j)=h(i,j)+(1.0-s)*s/2.0*(h(nx,j)+h(i,j-1)+h(i+1,j)+h(i,j+1)-4.0*h(i,j)) &
   		 				+(s**2/4.0)*(h(nx,j+1)+h(nx,j-1)+h(i+1,j-1)+h(i+1,j+1)-4.0*h(i,j))
   		elseif(i.eq.nx)then
   		 tmp(i,j)=h(i,j)+(1.0-s)*s/2.0*(h(i-1,j)+h(i,j-1)+h(1,j)+h(i,j+1)-4.0*h(i,j)) &
   		 				+(s**2/4.0)*(h(i-1,j+1)+h(i-1,j-1)+h(1,j-1)+h(1,j+1)-4.0*h(i,j))
   		else
   		 tmp(i,j)=h(i,j)+(1.0-s)*s/2.0*(h(i-1,j)+h(i,j-1)+h(i+1,j)+h(i,j+1)-4.0*h(i,j)) &
   		 				+(s**2/4.0)*(h(i-1,j+1)+h(i-1,j-1)+h(i+1,j-1)+h(i+1,j+1)-4.0*h(i,j))
   	  endif
   	end do
   end do
   h(:,2:ny-1)=tmp(:,2:ny-1)
  end subroutine smooth
  
  subroutine uv_trans(u_d,v_d,u,v)
   implicit none
   real(kind=8) u(:,:),v(:,:),u_d(:,:),v_d(:,:)
   integer i,j
   
   do j=1,ny
   	u(:,j)=(u_d(:,j)+u_d(:,j+1))/2.0
   end do
   
   do i=1,nx
   	if(i.ne.nx)then
   	 v(i,:)=(v_d(i,:)+v_d(i+1,:))/2.0
   	else
   	 v(i,:)=(v_d(i,:)+v_d(1,:))/2.0
    endif
   end do
  
  end subroutine uv_trans
  
  subroutine w_c_grid(w_c,w_d,uc,vc,ubc,vbc,div,Ic,Bc,Bc2,Fc,h_d,a_c,f_c,g_c,tao_coef)
   implicit none
   real(kind=8) w_c(:,:),w_d(:,:),uc(:,:),vc(:,:),theta,dx,dy,theta1,theta2,tmp1,tmp2,tmp3
   real(kind=8) ubc(:,:),vbc(:,:),tmp4,tmp5,tmp6,tmp(nx,ny),ub(nx,ny),vb(nx,ny),tmp8,pr_ratio
   real(kind=8) Ic(:,:),Bc(:,:),h_d(:,:),div(:,:),a_c(:,:),f_c(:,:),g_c(:,:),Fc(:,:),tao_coef(:,:),Bc2(:,:)
   integer i,j
   
   
   ub(1:nx-1,:)=(ubc(1:nx-1,:)+ubc(2:nx,:))/2.0D+00
   ub(nx,:)=(ubc(nx,:)+ubc(1,:))/2.0D+00
   
   vb(:,1:ny)=(vbc(:,1:ny)+vbc(:,2:ny+1))/2.0D+00
   
   tmp=0.0D+00
   dy=r*dtheta*pi/180.0
   do j=1,ny
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	theta1=-mlat+(j-1)*dtheta
   	theta2=-mlat+j*dtheta
   	
   	
   	do i=1,nx
   		if(i.ne.nx)then
  			tmp1=(uc(i+1,j)-uc(i,j))/dx
  			tmp2=(ubc(i+1,j)-ubc(i,j))/dx
  		else
  			tmp1=(uc(1,j)-uc(i,j))/dx
  			tmp2=(ubc(1,j)-ubc(i,j))/dx
  		endif
  		
  		tmp3=(vc(i,j+1)*cos(theta2*pi/180.0)-vc(i,j)*cos(theta1*pi/180.0)) &
  				/dy/cos(theta*pi/180.0) 
  				
  				
  		tmp4=(vbc(i,j+1)*cos(theta2*pi/180.0)-vbc(i,j)*cos(theta1*pi/180.0)) &
  				/dy/cos(theta*pi/180.0) 
  		
      if(iwater.eq.1)then 
  		  tmp6=(w_d(i,j)-qm)*alpha1-alpha*h_d(i,j)
        tmp6=tmp6*d2*tao_coef(i,j)
        
        
        !pr_ratio=abs(tmp6)/tao_coef(i,j)
        
        !==========================
        !scheme 1
        !if(pr_ratio.le.rl)then
        !else if(pr_ratio.gt.rl.and.pr_ratio.le.rh)then
        !  tmp6=sign(1.0D+00,tmp6) &
        !  & *((1.0D+00-(pr_ratio-rl))*(pr_ratio-rl)*r_damp2*tao_coef(i,j)+tao_coef(i,j)*rl)
        !else
        !  tmp6=sign(1.0D+00,tmp6) &
        !  & *((1.0D+00-(rh-rl))*(rh-rl)*r_damp2*tao_coef(i,j)+tao_coef(i,j)*rl)
        !end if
       !===========================
       !scheme 2
       ! if(pr_ratio.le.rl)then
        !do nothing
        
        !else
        !  tmp6=(tao_coef(i,j)*0.1+tao_coef(i,j)*(pr_ratio-0.1) &
        !  & *exp(-r_damp*(pr_ratio-0.1)))*sign(1.0D+00,tmp6)
        !end if
        !===========================
        !scheme 3
        !  tmp6=tmp6*exp(-((theta+0.0)/10.0D+00)**2*1.5D+00)
        
        !============================
        
      else if(iwave.eq.1)then
        tmp6=hm*a_c(i,j)
      end if
  		
  		if(inonlinear.eq.1)then
  	   if(tmp6.gt.0.0D+00)then	
  		  tmp5=w_d(i,j)-(dt/2.0)*tmp6
  		 else
  		  tmp5=w_d(i,j)
  		 endif
  		else
        !if(abs(theta).lt.9.0)then
        !tmp8=10.0*exp(-theta*theta/60.0)/3600/24/9.8/1000*40000.0
          
        !if((tmp6+tmp8).gt.0.0D+00)then
  			tmp5=w_d(i,j)-(dt/2.0)*tmp6
        !end if
  		endif
  		
  		if(iboundary.eq.0)then
  		 if(ib.eq.1)then
  		  tmp(i,j)=-(dt/2.0)*Ic(i,j)*tmp1*b-(dt/2.0)*Bc(i,j)*d*tmp2*b-(dt/2.0)*Ic(i,j)*tmp3*b-(dt/2.0)*Bc(i,j)*d*tmp4*b+tmp5
  		 else
  		  tmp(i,j)=-(dt/2.0)*Ic(i,j)*tmp1-(dt/2.0)*Bc(i,j)*d*tmp2-(dt/2.0)*Ic(i,j)*tmp3-(dt/2.0)*Bc(i,j)*d*tmp4+tmp5
  		 endif
  		else
  		 tmp(i,j)=-(dt/2.0)*Ic(i,j)*tmp1-(dt/2.0)*Ic(i,j)*tmp3-(dt/2.0)*Bc(i,j)*d*div(i,j)+tmp5
  	  endif
      
!      if(iadv_x.eq.1)then
!        if(i.eq.1)then
!          tmp(i,j)=tmp(i,j)+(f_c(nx,j)-f_c(1,j))
!        else
!          tmp(i,j)=tmp(i,j)+(f_c(i-1,j)-f_c(i,j))
!        end if
!      end if
  		
!      if(iadv_y.eq.1)then
!        if(j.ne.1.and.j.ne.ny)then
!          tmp(i,j)=tmp(i,j)+(g_c(i,j-1)-g_c(i,j))
!        end if
!      end if

      if(iadv_y.eq.1)then
  		if(j.ne.1.and.j.ne.ny)then
       if(iadv_y_bl.eq.1)then
  		  tmp(i,j)=tmp(i,j)-(dt/2.0)*(Bc2(i,j+1)-Bc2(i,j-1))/(2.0*dy)*(vbc(i,j)+vbc(i,j+1))/2.0*d
       end if
       if(iadv_y_f.eq.1)then
  		  tmp(i,j)=tmp(i,j)-(dt/2.0)*(Ic(i,j+1)-Ic(i,j-1))/(2.0*dy)*(vc(i,j)+vc(i,j+1))/2.0
       end if
  	  endif
  	  endif
      
      if(iadv_x.eq.1)then
  		  if(i.eq.1)then
          tmp(i,j)=tmp(i,j)-(dt/2.0)*(Bc2(i+1,j)-Bc2(nx,j))/(2.0*dx)*(ubc(i,j)+ubc(i+1,j))/2.0*d
  		    tmp(i,j)=tmp(i,j)-(dt/2.0)*(Ic(i+1,j)-Ic(nx,j))/(2.0*dx)*(uc(i,j)+uc(i+1,j))/2.0
        else if(i.eq.nx)then
          tmp(i,j)=tmp(i,j)-(dt/2.0)*(Bc2(1,j)-Bc2(i-1,j))/(2.0*dx)*(ubc(i,j)+ubc(1,j))/2.0*d
  		    tmp(i,j)=tmp(i,j)-(dt/2.0)*(Ic(1,j)-Ic(i-1,j))/(2.0*dx)*(uc(i,j)+uc(1,j))/2.0
        else
  		    tmp(i,j)=tmp(i,j)-(dt/2.0)*(Bc2(i+1,j)-Bc2(i-1,j))/(2.0*dx)*(ubc(i,j)+ubc(i+1,j))/2.0*d
  		    tmp(i,j)=tmp(i,j)-(dt/2.0)*(Ic(i+1,j)-Ic(i-1,j))/(2.0*dx)*(uc(i,j)+uc(i+1,j))/2.0
        end if
      endif
      
      if(i.ne.nx)then
        tmp(i,j)=tmp(i,j)-dt/2.0*d3*(uc(i,j)+uc(i+1,j))/2.0-dt/2.0*d4*(ubc(i,j)+ubc(i+1,j))/2.0
      else
        tmp(i,j)=tmp(i,j)-dt/2.0*d3*(uc(i,j)+uc(1,j))/2.0-dt/2.0*d4*(ubc(i,j)+ubc(1,j))/2.0
      end if
      
      if(iEvp.eq.1)then
        tmp(i,j)=tmp(i,j)+dt/2.0*Fc(i,j)*sqrt(ub(i,j)**2+vb(i,j)**2)/4.0
      end if
      
  	end do 	
	 end do
   w_c=tmp!-nu1*dt/2.0*w_d
 end subroutine w_c_grid
  
  subroutine w_d_grid(w_d,u_c,v_c,ub_c,vb_c,div,div_q,divb_q,w_tend,Ic,Bc,Bc2,Fc,h_c,w_c,a_d,f_d,g_d,tao_coef)
   implicit none
   real(kind=8) w_d(:,:),u_c(:,:),v_c(:,:),theta,dx,dy,theta1,theta2,tmp1,tmp2,tmp3
   real(kind=8) ub_c(:,:),vb_c(:,:),tmp4,tmp5,tmp6,tmp(nx,ny),w_tend(:,:),ub(nx,ny),vb(nx,ny),tmp8,pr_ratio
   real(kind=8) Ic(:,:),Bc(:,:),h_c(:,:),w_c(:,:),div(:,:),div_q(:,:),divb_q(:,:),a_d(:,:),f_d(:,:),g_d(:,:),Fc(:,:),Bc2(:,:)
   real(kind=8) tao_coef(:,:)
   integer i,j
   
   
   ub(1:nx-1,:)=(ub_c(1:nx-1,:)+ub_c(2:nx,:))/2.0D+00
   ub(nx,:)=(ub_c(nx,:)+ub_c(1,:))/2.0D+00
   
   vb(:,1:ny)=(vb_c(:,1:ny)+vb_c(:,2:ny+1))/2.0D+00
   
   tmp=0.0D+00
   dy=r*dtheta*pi/180.0
   do j=1,ny
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	theta1=-mlat+(j-1)*dtheta
   	theta2=-mlat+j*dtheta
   	
   	do i=1,nx
   		if(i.ne.nx)then
  			tmp1=(u_c(i+1,j)-u_c(i,j))/dx
  			tmp2=(ub_c(i+1,j)-ub_c(i,j))/dx
  		else
  			tmp1=(u_c(1,j)-u_c(i,j))/dx
  			tmp2=(ub_c(1,j)-ub_c(i,j))/dx
  		endif
  		
  		tmp3=(v_c(i,j+1)*cos(theta2*pi/180.0)-v_c(i,j)*cos(theta1*pi/180.0)) &
  			  /dy/cos(theta*pi/180.0) 
  				
  				
  		tmp4=(vb_c(i,j+1)*cos(theta2*pi/180.0)-vb_c(i,j)*cos(theta1*pi/180.0)) &
  			  /dy/cos(theta*pi/180.0)
  			  
  		if(iwater.eq.1)then
        tmp6=(w_c(i,j)-qm)*alpha1-alpha*h_c(i,j)
        tmp6=tmp6*d2*tao_coef(i,j)
        
        !pr_ratio=abs(tmp6)/tao_coef(i,j)
        
        !==========================
        !scheme 1
        !if(pr_ratio.le.rl)then
        !else if(pr_ratio.gt.rl.and.pr_ratio.le.rh)then
        !  tmp6=sign(1.0D+00,tmp6) &
        !  & *((1.0D+00-(pr_ratio-rl))*(pr_ratio-rl)*r_damp2*tao_coef(i,j)+tao_coef(i,j)*rl)
        !else
        !  tmp6=sign(1.0D+00,tmp6) &
        !  & *((1.0D+00-(rh-rl))*(rh-rl)*r_damp2*tao_coef(i,j)+tao_coef(i,j)*rl)
        !end if
       !===========================
       !scheme 2
       ! if(pr_ratio.le.rl)then
        !do nothing
        
       ! else
       !   tmp6=(tao_coef(i,j)*0.1+tao_coef(i,j)*(pr_ratio-0.1) &
       !   & *exp(-r_damp*(pr_ratio-0.1)))*sign(1.0D+00,tmp6)
       ! end if
        !===========================
        !scheme 3
        !  tmp6=tmp6*exp(-((theta+0.0)/10.0D+00)**2*1.5D+00)
        
        !===========================
        
      else if(iwave.eq.1)then
        tmp6=hm*a_d(i,j)
      end if
  		
  		if(inonlinear.eq.1)then
  		 if(tmp6.gt.0.0D+00)then	
  		  tmp5=w_d(i,j)-dt*tmp6
  		 else
  		  tmp5=w_d(i,j)
  		 endif
  		else
        !if(abs(theta).lt.9.0)then
        !tmp8=10.0*exp(-theta*theta/60.0)/3600/24/9.8/1000*40000.0
          
        !if((tmp6+tmp8).gt.0.0D+00)then
  			tmp5=w_d(i,j)-dt*tmp6
        !end if
  		endif
  		
  		if(iboundary.eq.0)then
  		 if(ib.eq.1)then
  		  tmp(i,j)=-dt*Ic(i,j)*tmp1*b-dt*Bc(i,j)*d*tmp2*b-dt*Ic(i,j)*tmp3*b-dt*Bc(i,j)*d*tmp4*b+tmp5
  		 else
  		  tmp(i,j)=-dt*Ic(i,j)*tmp1-dt*Bc(i,j)*d*tmp2-dt*Ic(i,j)*tmp3-dt*Bc(i,j)*d*tmp4+tmp5
  		 endif
  		else
  		 tmp(i,j)=-dt*Ic(i,j)*tmp1-dt*Ic(i,j)*tmp3-dt*Bc(i,j)*d*div(i,j)+tmp5
  		endif
  		
  		div_q(i,j)=-Ic(i,j)*tmp1-Bc(i,j)*d*tmp2-Ic(i,j)*tmp3-Bc(i,j)*d*tmp4
      divb_q(i,j)=-Bc(i,j)*d*tmp2-Bc(i,j)*d*tmp4

  		if(tmp6.gt.0.0D+00)then
  		 w_tend(i,j)=div_q(i,j)-d2*tmp6
  		else
  		 w_tend(i,j)=div_q(i,j)
  		endif
  		
!      if(iadv_x.eq.1)then
!        if(i.eq.1)then
!          tmp(i,j)=tmp(i,j)+(f_d(nx,j)-f_d(1,j))
!        else
!          tmp(i,j)=tmp(i,j)+(f_d(i-1,j)-f_d(i,j))
!        end if
!      end if
  		
!      if(iadv_y.eq.1)then
!        if(j.ne.1.and.j.ne.ny)then
!          tmp(i,j)=tmp(i,j)+(g_d(i,j-1)-g_d(i,j))
!        end if
!      end if

      if(iadv_y.eq.1)then
  		if(j.ne.1.and.j.ne.ny)then
       if(iadv_y_bl.eq.1)then
  		  tmp(i,j)=tmp(i,j)-dt*(Bc2(i,j+1)-Bc2(i,j-1))/(2.0*dy)*(vb_c(i,j)+vb_c(i,j+1))/2.0*d
       end if
       if(iadv_y_f.eq.1)then
  		  tmp(i,j)=tmp(i,j)-dt*(Ic(i,j+1)-Ic(i,j-1))/(2.0*dy)*(v_c(i,j)+v_c(i,j+1))/2.0
       end if
  	  endif
  	  endif
      
      if(iadv_x.eq.1)then
  		  if(i.eq.1)then
          tmp(i,j)=tmp(i,j)-dt*(Bc2(i+1,j)-Bc2(nx,j))/(2.0*dx)*(ub_c(i,j)+ub_c(i+1,j))/2.0*d
  		    tmp(i,j)=tmp(i,j)-dt*(Ic(i+1,j)-Ic(nx,j))/(2.0*dx)*(u_c(i,j)+u_c(i+1,j))/2.0
        else if(i.eq.nx)then
          tmp(i,j)=tmp(i,j)-dt*(Bc2(1,j)-Bc2(i-1,j))/(2.0*dx)*(ub_c(i,j)+ub_c(1,j))/2.0*d
  		    tmp(i,j)=tmp(i,j)-dt*(Ic(1,j)-Ic(i-1,j))/(2.0*dx)*(u_c(i,j)+u_c(1,j))/2.0
        else
  		    tmp(i,j)=tmp(i,j)-dt*(Bc2(i+1,j)-Bc2(i-1,j))/(2.0*dx)*(ub_c(i,j)+ub_c(i+1,j))/2.0*d
  		    tmp(i,j)=tmp(i,j)-dt*(Ic(i+1,j)-Ic(i-1,j))/(2.0*dx)*(u_c(i,j)+u_c(i+1,j))/2.0
        end if
  	  endif
      
      if(i.ne.nx)then
        tmp(i,j)=tmp(i,j)-dt*d3*(u_c(i,j)+u_c(i+1,j))/2.0-dt*d4*(ub_c(i,j)+ub_c(i+1,j))/2.0
      else
        tmp(i,j)=tmp(i,j)-dt*d3*(u_c(i,j)+u_c(1,j))/2.0-dt*d4*(ub_c(i,j)+ub_c(1,j))/2.0
      end if
  		
      if(iEvp.eq.1)then
        tmp(i,j)=tmp(i,j)+dt*Fc(i,j)*sqrt(ub(i,j)**2+vb(i,j)**2)/4.0
      end if
      
  	end do  	 	
	 end do
   w_d=tmp!-nu1*dt*w_c
  end subroutine w_d_grid
  
  
  subroutine a_c_grid(w_d,a_c)
   implicit none
   real(kind=8) w_d(:,:),a_c(:,:)
   
   !where(w_d.gt.0.0D+00)
    a_c=a_c+gamma*(am)*w_d*(dt/2.0)!-nu1*(dt/2.0)*a_c
   !elsewhere
   ! a_c=0.0D+00
   !endwhere
   
  end subroutine a_c_grid
  
  subroutine a_d_grid(w_c,a_d)
   implicit none
   real(kind=8) w_c(:,:),a_d(:,:)
   
   !where(w_c.gt.0.0D+00)
    a_d=a_d+gamma*(am)*w_c*dt!-nu1*dt*a_d
   !elsewhere
   ! a_d=0.0D+00
   !endwhere
   
  end subroutine a_d_grid
  
  subroutine divb(h,div)
   implicit none
   real(kind=8) h(:,:),div(:,:),y,db1,db2,db3,dx,dy,theta,theta1,theta2,tmp1,tmp2,tmp3,tmp4
   integer i,j
   
   dy=r*dtheta*pi/180.0
   do j=2,ny-1
   	theta=-mlat+dtheta/2.0+(j-1)*dtheta
   	dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
   	y=theta*r*pi/180.0
   	theta1=theta-dtheta/2.0
   	theta2=theta+dtheta/2.0
   	
    do i=1,nx	
     db1=-Ec/(Ec**2+beta**2*y**2)
     db2=beta/(Ec**2+beta**2*y**2)-2.0D+00*beta**3*y**2/(Ec**2+beta**2*y**2)**2
     db3=2.0D+00*Ec*beta**2*y/(Ec**2+beta**2*y**2)**2
     
   	 if(i.eq.1)then
   			tmp1=(h(i+1,j)+h(nx,j)-2.0D+00*h(i,j))/dx**2
   			tmp3=(h(i+1,j)-h(nx,j))/(2.0D+00*dx)
   	 elseif(i.eq.nx)then
   			tmp1=(h(1,j)+h(i-1,j)-2.0D+00*h(i,j))/dx**2
   			tmp3=(h(1,j)-h(i-1,j))/(2.0D+00*dx)
   	 else
   			tmp1=(h(i+1,j)+h(i-1,j)-2.0D+00*h(i,j))/dx**2
   			tmp3=(h(i+1,j)-h(i-1,j))/(2.0D+00*dx)
   	 endif
   	 
   	 tmp2=((h(i,j+1)-h(i,j))*cos(theta2*pi/180.0)-(h(i,j)-h(i,j-1))*cos(theta1*pi/180.0)) &
   			   /dy**2/cos(theta*pi/180.0)
   	 tmp4=(h(i,j+1)-h(i,j-1))/(2.0D+00*dy)
   	 
   	 div(i,j)=db1*(tmp1+tmp2)+db2*tmp3+db3*tmp4
   	 !div(i,j)=db2*tmp3+db3*tmp4
   	 !div(i,j)=db1*(tmp1+tmp2)
   	 !div(i,j)=db1*tmp1
   	 !div(i,j)=db1*tmp2
     if(ilw.eq.1)then
   	  div(i,j)=db1*tmp2+db3*tmp4
     end if
   	 !div(i,j)=db2*tmp3+db1*tmp1
   	 !div(i,j)=db2*tmp3
    end do
   end do
   div=div*g
   
  end subroutine divb
  
!***************PPM scheme in x direction******************
 subroutine ppm_x(a,f,u,dx,dt,nx)
 !PPM scheme for both x direction
 
  implicit none
  real(kind=8) a(nx),u(nx),da1(nx),ar(nx),al(nx),f(nx),y(nx),x(nx),a6(nx),da(nx),a1(nx),a2(nx),a3(nx),a4(nx),one(nx),delta(nx)
  real(kind=8) fl(nx),fr(nx),cn(nx),cn1(nx),a0(3*nx),fl1(3*nx),fr1(3*nx),dx,dt
  integer i,j(nx),j1(nx),k(nx),nx
  
  f=0.0D+00  
  
  !one=1.0
  cn=u*dt/dx
  
  
  j=(/(i,i=1,nx)/)
  where(cn.gt.0.0)
    j1=int(j+1-cn)
  elsewhere
    j1=int(j-cn)
  endwhere
  k=int(cn)
  cn1=cn-k
  
  y=cn1
  x=abs(y)
  
  !********************
  !calculating Eq. (1.7) 
  da1(2:nx-1)=0.5*(a(3:nx)-a(1:nx-2))
  da1(1)=0.5*(a(2)-a(nx))
  da1(nx)=0.5*(a(1)-a(nx-1))
  !********************
  
  !********************
  !calculating Eq. (1.8)
  delta(2:nx-1)=(a(3:nx)-a(2:nx-1))*(a(2:nx-1)-a(1:nx-2))
  delta(1)=(a(2)-a(1))*(a(1)-a(nx))
  delta(nx)=(a(1)-a(nx))*(a(nx)-a(nx-1))
  
  
  where(delta(2:nx-1).gt.0.0)
    da1(2:nx-1)=sign(1.0D+00,da1(2:nx-1))*min(abs(da1(2:nx-1)),2.0*abs(a(2:nx-1)-a(1:nx-2)),2.0*abs(a(3:nx)-a(2:nx-1)))
  elsewhere
    da1(2:nx-1)=0.0
  endwhere
    
  
  if(delta(1) >0 ) then
    da1(1)= sign(1.0D+00,da1(1))*min(abs(da1(1)),2.0*abs(a(1)-a(nx)),2.0*abs(a(2)-a(1)))
  else
    da1(1)=0.0
  endif
  
  if(delta(nx) >0 ) then
    da1(nx)= sign(1.0D+00,da1(nx))*min(abs(da1(nx)),2.0*abs(a(nx)-a(nx-1)),2.0*abs(a(1)-a(nx)))
  else
    da1(nx)=0.0
  endif
  !************************************************
  
  !**********************
  !calculating Eq. (1.6)
  ar(1:nx-1)=0.5*(a(1:nx-1)+a(2:nx))-(1.0/6.0)*(da1(2:nx)-da1(1:nx-1))
  ar(nx)=0.5*(a(nx)+a(1))-(1.0/6.0)*(da1(1)-da1(nx))
  
  al(2:nx)=ar(1:nx-1)
  al(1)=ar(nx)
  !**********************
  
  !**********************
  !calulating Eq. (1.10)
  !also see appendix C of Lin and Rood (1994)
  a6=6.0*(a-0.5*(al+ar))   
  da=ar-al
  a1=(ar-a)*(a-al)
  a2=a6*da
  a3=da**2
  a4=-1.0*a3
  
  where( a1.le.0.0)
    ar=a
    al=a
    a6=0.0
  elsewhere(a2.gt.a3)
    a6=3.0*(ar-a)
    al=ar-a6
  elsewhere(a2.lt.a4)
    a6=3.0*(al-a)
    ar=al-a6
  endwhere
  !**********************
  
  
  !**********************
  !calculating Eq. (1.12)
  da=ar-al
  
  fl=ar-(x/2.0)*(da-(1.0-2.0/3.0*x)*a6)
  fr(1:nx-1)=al(2:nx)+(x(1:nx-1)/2.0)*(da(2:nx)+(1.0-2.0/3.0*x(1:nx-1))*a6(2:nx))
  fr(nx)=al(1)+(x(nx)/2.0)*(da(1)+(1.0-2.0/3.0*x(nx))*a6(1))
  !**********************
  
  !**********************
  !calculating fraction and integer parts of Courant number, see Lin and Rood (1994)
  
  
  a0(1:nx)=a
  a0(nx+1:2*nx)=a
  a0(2*nx+1:3*nx)=a
  
  fl1(1:nx)=fl
  fl1(nx+1:2*nx)=fl
  fl1(2*nx+1:3*nx)=fl
  
  fr1(1:nx)=fr
  fr1(nx+1:2*nx)=fr
  fr1(2*nx+1:3*nx)=fr
  
  j1=j1+nx
  
  !fraction part******
  where(cn1.gt.0.0D+00)
    f=fl1(j1)*cn1
  elsewhere
    f=fr1(j1)*cn1
  endwhere
  !*************
  
  !integer part*********
  do i=1,nx
    if(k(i)>=1)then
      f(i)=sum(a0(i+nx-k(i)+1:i+nx))+f(i)
    else if(k(i)<=-1) then
      f(i)=sum(a0(i+nx+1:i+nx-k(i)))*(-1.0)+f(i)
    endif
  end do
  !**********************
  
 end subroutine ppm_x

!**********************************

!***************PPM scheme in x direction******************
 subroutine ppm_y(a,f,u,dx,dt,nx)
 !PPM scheme for both y direction
 !lateral flux is zero
 
  implicit none
  real(kind=8) a(nx),u(nx),da1(nx),ar(nx),al(nx),f(nx),y(nx),x(nx),a6(nx),da(nx),a1(nx),a2(nx),a3(nx),a4(nx),one(nx),delta(nx)
  real(kind=8) fl(nx),fr(nx),cn(nx),dx,dt
  integer i,j(nx),k(nx),nx
  
  f=0.0D+00  
  
  !one=1.0
  cn=u*dt/dx
  
  
  j=(/(i,i=1,nx)/)
  
  
  y=cn
  x=abs(y)
  
  !********************
  !calculating Eq. (1.7) 
  da1(2:nx-1)=0.5*(a(3:nx)-a(1:nx-2))
  da1(1)=0.5*(a(2)-0.0D+00)
  da1(nx)=0.5*(0.0D+00-a(nx-1))
  !********************
  
  !********************
  !calculating Eq. (1.8)
  delta(2:nx-1)=(a(3:nx)-a(2:nx-1))*(a(2:nx-1)-a(1:nx-2))
  delta(1)=(a(2)-a(1))*(a(1)-0.0D+00)
  delta(nx)=(0.0D+00-a(nx))*(a(nx)-a(nx-1))
  
  
  where(delta(2:nx-1).gt.0.0)
    da1(2:nx-1)=sign(1.0D+00,da1(2:nx-1))*min(abs(da1(2:nx-1)),2.0*abs(a(2:nx-1)-a(1:nx-2)),2.0*abs(a(3:nx)-a(2:nx-1)))
  elsewhere
    da1(2:nx-1)=0.0
  endwhere
    
  
  if(delta(1) >0 ) then
    da1(1)= sign(1.0D+00,da1(1))*min(abs(da1(1)),2.0*abs(a(1)-0.0D+00),2.0*abs(a(2)-a(1)))
  else
    da1(1)=0.0
  endif
  
  if(delta(nx) >0 ) then
    da1(nx)= sign(1.0D+00,da1(nx))*min(abs(da1(nx)),2.0*abs(a(nx)-a(nx-1)),2.0*abs(0.0D+00-a(nx)))
  else
    da1(nx)=0.0
  endif
  !************************************************
  
  !**********************
  !calculating Eq. (1.6)
  ar(1:nx-1)=0.5*(a(1:nx-1)+a(2:nx))-(1.0/6.0)*(da1(2:nx)-da1(1:nx-1))
  ar(nx)=0.5*(a(nx)+0.0D+00)-(1.0/6.0)*(0.0D+00-da1(nx))
  
  al(2:nx)=ar(1:nx-1)
  al(1)=0.5*(0.0D+00+a(1))-(1.0/6.0)*(da1(1)-0.0D+00)
  !**********************
  
  !**********************
  !calulating Eq. (1.10)
  !also see appendix C of Lin and Rood (1994)
  a6=6.0*(a-0.5*(al+ar))   
  da=ar-al
  a1=(ar-a)*(a-al)
  a2=a6*da
  a3=da**2
  a4=-1.0*a3
  
  where( a1.le.0.0)
    ar=a
    al=a
    a6=0.0
  elsewhere(a2.gt.a3)
    a6=3.0*(ar-a)
    al=ar-a6
  elsewhere(a2.lt.a4)
    a6=3.0*(al-a)
    ar=al-a6
  endwhere
  !**********************
  
  
  !**********************
  !calculating Eq. (1.12)
  da=ar-al
  
  fl(1:nx-1)=ar-(x(1:nx-1)/2.0)*(da-(1.0-2.0/3.0*x(1:nx-1))*a6)
  fr(1:nx-1)=al(2:nx)+(x(1:nx-1)/2.0)*(da(2:nx)+(1.0-2.0/3.0*x(1:nx-1))*a6(2:nx))
  fr(nx)=0.0D+00
  fl(nx)=0.0D+00
  !**********************
  
  !**********************
  
  
  
  where(cn.gt.0.0D+00)
    f=fl*cn
  elsewhere
    f=fr*cn
  endwhere
  
  f(nx)=0.0D+00
  
  !**********************
  
 end subroutine ppm_y

 !**********************************
 
 
 subroutine w_c_adv(u_d,v_d,Ic,f_c,g_c)
  implicit none
  !horizontal advection of moisture in C grid
  real(kind=8) u_d(:,:),v_d(:,:),Ic(:,:),f_c(:,:),g_c(:,:)
  real(kind=8) dx,dy,theta,u(nx,ny),v(nx,ny)
  integer i,j
  
  u(:,1:ny)=(u_d(:,1:ny)+u_d(:,2:ny+1))/2.0D+00
  v(1:nx-1,:)=(v_d(1:nx-1,:)+v_d(2:nx,:))/2.0D+00
  v(nx,:)=(v_d(1,:)+v_d(nx,:))/2.0D+00
  
  dy=r*dtheta*pi/180.0
  
  if(iadv_x.eq.1)then
    do j=1,ny
      theta=-mlat+dtheta/2.0+(j-1)*dtheta
      dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
      call ppm_x(Ic(:,j),f_c(:,j),u(:,j),dx,dt/2.0D+00,nx)
    end do
  end if
  
  if(iadv_y.eq.1)then
    do i=1,nx
      call ppm_y(Ic(i,:),g_c(i,:),v(i,:),dy,dt/2.0D+00,ny)
    end do
  end if
 end subroutine w_c_adv
 
 subroutine w_d_adv(u_c,v_c,Ic,f_d,g_d)
  implicit none
  !horizontal advection of moisture in D grid
  real(kind=8) u_c(:,:),v_c(:,:),Ic(:,:),f_d(:,:),g_d(:,:)
  real(kind=8) dx,dy,theta,u(nx,ny),v(nx,ny)
  integer i,j
  
  u(1:nx-1,:)=(u_c(1:nx-1,:)+u_c(2:nx,:))/2.0D+00
  u(nx,:)=(u_c(nx,:)+u_c(1,:))/2.0D+00
  v(:,1:ny)=(v_c(:,1:ny)+v_c(:,2:ny+1))/2.0D+00
  
  dy=r*dtheta*pi/180.0
  
  if(iadv_x.eq.1)then
    do j=1,ny
      theta=-mlat+dtheta/2.0+(j-1)*dtheta
      dx=r*dlambda*cos(theta*pi/180.0)*pi/180.0
      call ppm_x(Ic(:,j),f_d(:,j),u(:,j),dx,dt,nx)
    end do
  end if
  
  if(iadv_y.eq.1)then
    do i=1,nx
      call ppm_y(Ic(i,:),g_d(i,:),v(i,:),dy,dt,ny)
    end do
  end if
 end subroutine w_d_adv
  
 
 subroutine transform(a,b)
  implicit none
  real(kind=8) a(nx,ny),b(nx,ny),c,y,theta,dy,l0,c2
  integer i,j
 
  l0=sqrt(50.0D+00/beta)
  
  dy=dtheta*pi*r/180.0/l0
  
  do i=1,nx
  c=0
  c2=0
    do j=1,ny
      theta=-mlat+dtheta/2.0+(j-1)*dtheta
      y=theta*pi*r/180.0D+00/l0
    
      !c=c+a(i,j)*exp(-y**2/2.0D+00)/sqrt(sqrt(pi))*dy
      c=c+a(i,j)*exp(-y**2/2.0D+00)/sqrt(pi)*dy
      !c2=c2+a(i,j)*exp(-y**2/2.0D+00)*2.0*(2.0*y**2-1.0)/sqrt(8.0*sqrt(pi))*dy
      c2=c2+a(i,j)*exp(-y**2/2.0D+00)*2.0*(2.0*y**2-1.0)/(8.0*sqrt(pi))*dy
    end do
    
    do j=1,ny
      theta=-mlat+dtheta/2.0+(j-1)*dtheta
      y=theta*pi*r/180.0D+00/l0
      b(i,j)=c*exp(-y**2/2.0D+00)!/sqrt(sqrt(pi))
      
      if(im.eq.2)then
        b(i,j)=b(i,j)+c2*exp(-y**2/2.0D+00)*2.0*(2.0*y**2-1.0)!/sqrt(8.0*sqrt(pi))
      end if
    end do 
  end do
 end subroutine transform 
end program
