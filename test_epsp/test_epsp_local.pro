PRO test_epsp_local
; reads for each star the radial modes and computes epsp from a linear fit for 3 "central" modes

basic_colors

;define plotting symbol (filled dots)
theta=2.*!pi*findgen(21)/20
usersym,sin(theta),cos(theta),/fill

spawn,'ls ../datfileslistAYvonne/*.dat > stars.txt'
readcol,'stars.txt',stars,format='(a)'
nstars=n_elements(stars)

readcol,'AGB.txt',AGB,format='(a)'

dir='results_listAYvonne'
set_plot,'PS',/copy,/interpolate
device, FILENAME='epsp_'+dir+'02.eps',xsize=21.0,ysize=14.0,yoffset=1.0,/color,/encapsulated,bits_per_pixel=24
!x.range=[1,3]
!y.range=[0,1.5]
!x.title='Deltanu'
!y.title='epsp'
plot,[1,3],[0,1.5],color=0,background=-1,position=[0.13,0.13,0.96,0.98],xthick=5,ythick=5,thick=5,charthick=5,charsize=1.55,/nodata

count=0
FOR i=0, nstars-1 DO BEGIN
  starxx=strsplit(stars(i),'/',/EXTRACT)
  starx=strsplit(starxx(2),'.',/EXTRACT)
  star=strsplit(starx(0),'_',/EXTRACT)
  star=star(0)
  sumfile = '../'+dir+'/'+star+'/summary.csv'
  myrasciistr,sumfile,'../'+dir+'/'+star+'/summary.csv'
  header=strsplit(sumfile(0),',',/EXTRACT)
  data=strsplit(sumfile(1),',',/EXTRACT)
  ind=where(header EQ 'numax',nind)
  numax=double(data(ind))
  file = '../'+dir+'/'+star+'/final_peaks_mle.csv'
  IF file_test(file) EQ 1 THEN BEGIN
   readcol,file,freq,ampl,lwd,freq_sd,ampl_sd,lwd_sd,conv,height,AIC,l,n,AIC1
   ind=where(l EQ 0,nind)
   IF nind GE 3 THEN BEGIN
    epsp_old=-1
    dnu_old=-1
    epsp_numax=-1
    dnu_numax=-1
    dif=-1
    FOR j=0,nind-3 DO BEGIN
      nx = n(ind(j:j+2))+1
      cof=linfit(nx,freq(ind(j:j+2)),measure_errors=freq_sd(ind(j:j+2)))
      epsp=cof(0)/cof(1)
      while epsp GT 1.0 DO BEGIN
        print,epsp
        nx = nx+1
        cof=linfit(nx,freq(ind(j:j+2)),measure_errors=freq_sd(ind(j:j+2)))
        epsp=cof(0)/cof(1)
        print,nx,epsp
      endwhile
      while epsp LT 0.0 DO BEGIN
        print,epsp
        nx = nx-1
        cof=linfit(nx,freq(ind(j:j+2)),measure_errors=freq_sd(ind(j:j+2)))
        epsp=cof(0)/cof(1)
        print,nx,epsp
      endwhile
      ;IF epsp GE 2.5 THEN epsp=epsp-1.d0
      ;IF epsp GE 1.5 THEN epsp=epsp-1.d0
      ;oplot,[cof(1),cof(1)],[epsp,epsp],psym=8
      ;IF epsp_old GT -1 and dnu_old GT -1 THEN oplot,[cof(1),dnu_old],[epsp,epsp_old]
      epsp_old=epsp
      dnu_old=cof(1)
      IF j EQ 0 THEN BEGIN
        epsp_numax=epsp
        dnu_numax=cof(1)
        ;dif=total(abs(freq(ind(j:j+2))-numax))
        dif=total(abs(freq(ind(j+1))-numax))
      ENDIF
      ;IF j GE 0 and total(abs(freq(ind(j:j+2))-numax)) LT dif THEN BEGIN
      IF j GE 0 and total(abs(freq(ind(j+1))-numax)) LT dif THEN BEGIN
        epsp_numax=epsp
        dnu_numax=cof(1)
        ;dif=total(abs(freq(ind(j:j+2))-numax))
        dif=total(abs(freq(ind(j+1))-numax))
      ENDIF
    ENDFOR
    oplot,[dnu_numax,dnu_numax],[epsp_numax,epsp_numax],psym=8,color=2
    ind=where(star EQ strtrim(string(AGB),2),nind)
    IF nind GT 0 THEN oplot,[dnu_numax,dnu_numax],[epsp_numax,epsp_numax],psym=8,color=4
    count=count+1
   ENDIF
  ENDIF 
ENDFOR
x=dindgen(10)/5.d0+1.d0
y=0.5+0.7*alog10(x)
oplot,x,y,linestyle=2
device,/close
stop
END