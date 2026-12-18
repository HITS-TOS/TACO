pro myrasciistr,vname,fname,skip=skip

;Read an ascii file, FNAME, into a string, VNAME
 
;INPUT
;      FNAME   (string)  Name of ascii, i.e., 'lines.ascii'
 
;OUTPUT
;      VNAME    fltarr(ncol,number of entries)
 
;KEYWORD
;      SKIP     the number of lines at the top of the file to be skipped
 
;History:  Written by S Frink, based on rascii by RP Butler
 

dummy = ' '  
crow = -1L

openr,unit,fname,/get_lun       ;open file for reading

IF n_elements(skip) EQ 1 THEN FOR n=1,skip DO readf,unit,dummy
  
str = ' '  
;vname = strarr(long(5.E6))
vname = strarr(long(5.E6))

WHILE eof(unit) EQ 0 DO BEGIN   ; step through lines in file
   readf,unit,str               ; read line in file
   crow = crow+1                ; increment index
   vname(crow)=str              ; store line in final array
ENDWHILE

free_lun,unit
vname=vname(0:crow)

END 
