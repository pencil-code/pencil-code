;
; $Id$
;
;  Read time_series.dat and sort data into structure or variables
;
;  Author: wd (Wolfgang.Dobler@kis.uni-freiburg.de)
;  $Date: 2007-08-03 13:32:52 $
;  $Revision: 1.24 $
;
;  14-nov-02/wolf: coded
;  27-nov-02/tony: ported to routine of standard structure
;  03-oct-13/MR  : handling of complex data in timeseries added
;
;  Requires: input_table.pro
;
;  Usage:
;    pc_read_ts, OBJECT=ts1           ; Read all into a structure (recommended)
;    plot, ts1.t, ts1.urms
;    help, ts1, /STRUCTURE
;
;    pc_read_ts, T=time, DT=timestep  ; Name variables (limited to those coded)
;
;    pc_read_ts, /HELP
;
;
function parse_tsheader, hline
COMPILE_OPT IDL2,HIDDEN
;
;  Split header line into the individual variable names.
;
  line  = strmid(hline,strpos(hline,'#')+1)
  line2 = strmid(hline,strpos(hline,'%')+1)
  if (strlen(line2) lt strlen(line)) then line=line2
  labels = ['']
;
; strsplit() is not available in IDL prior to 5.3 (and str_sep() was
; obsoleted after 5.2..), so we do this manually:
;
  while (line ne '') do begin
    while (strmid(line,0,1) eq '-') do $
      line = strmid(line,1)               ; remove leading '-'
    endlb = strpos(line,'-')
    labels = [labels, strmid(line,0,endlb)]
    line = strmid(line,endlb)
  endwhile
;
;  Eliminate empty labels.
;
  good = where(labels ne '')
  return, labels[good]
end
; ---------------------------------------------------------------------- ;
function list_idx, label, list
COMPILE_OPT IDL2,HIDDEN
;
;  Return index if label is contained in list, else 0.
;
  return, (where(list eq label))[0]
end
; ---------------------------------------------------------------------- ;
function in_list, label, list
COMPILE_OPT IDL2,HIDDEN
;
;  Return 1 if label is contained in list, else 0.
;
  if not is_defined(list) then return, 0
  return, (list_idx(label,list)+1) ne 0
end
; ---------------------------------------------------------------------- ;
pro pc_read_ts, $
    filename=filename, datadir=datadir, object=object, double=double, $ 
    print=print, quiet=quiet, help=help, verbose=verbose, $
    num=num, it=it, time=time, dt=dt, cdt=cdt, urms=urms, labels=labels, $
    ekin=ekin, eth=eth, rhom=rhom, ssm=ssm, trimfirst=trimfirst, $
    movingaverage=movingaverage, monotone=monotone, njump=njump, sepminus=sepminus
COMPILE_OPT IDL2,HIDDEN
;
;  If no meaningful parameters are given show some help!
;
  if ( keyword_set(help) ) then begin
    print, "Usage: "
    print, ""
    print, "pc_read_ts,  time=time,"
    print, "             object=object," 
    print, "             filename=filename," 
    print, "             movingaverage=maverage," 
    print, "             /print, /double, /quiet, /help"
    print, ""
    print, "Read time series data from time_series.dat into separate "
    print, "variables or a structure."
    print, ""
    print, " filename: specify the filename of the time series data   [string]"
    print, "           Default is 'time_series.dat'                           "
    print, " maverage: number of points to include in a moving       [integer]"
    print, "           average. (should probably be odd!)                     "
    print, "  datadir: specify the path to the data directory         [string]"
    print, "           containing the time series file.                       "
    print, "           Default is 'data'                                     "
    print, "           NB. if filename contains any / characters, datadir     "
    print, "               be ignored.                                        "
    print, "    njump: return time series data every njump lines     [integer]"
    print, "                                                                  "
    print, "      num: number of entries (valid - not commented out)    [long]"
    print, "       it: array of time step numbers                    [long(n)]"
    print, "     time: array containing time in code units          [float(n)]"
    print, "       dt: array of time step sizes                     [float(n)]"
    print, "      cdt: time step limit by CFL condition             [float(n)]"
    print, "     urms: RMS velocity                                 [float(n)]"
    print, "     ekin: total kinetic energy                         [float(n)]"
    print, "      eth: total thermal energy                         [float(n)]"
    print, "     rhom:                                              [float(n)]"
    print, "      ssm:                                              [float(n)]"
    print, ""
    print, "   object: optional structure in which to return all   [structure]"
    print, "           the above as tags   "
    print, ""
    print, "  /double: instruction to read all values as double precision    "
    print, "   /print: instruction to print all variables to standard output "
    print, "/monotone: trim data so that time is monotonously increasing"
    print, "   /quiet: instruction not to print any 'helpful' information    "
    print, "    /help: display this usage information, and exit              "
    return
  endif
;
;  Default data directory.
;
  datadir = pc_get_datadir(datadir)
  default_filename = 'time_series.dat'
  if (file_test (datadir+'/time_series.h5')) then default_filename = 'time_series.h5'
  default, filename, default_filename
  default, monotone, 0
  default, njump, 1
  default, movingaverage,0
  default, sepminus, 1
  default, double, 0
;
; Load HDF5 timeseries if requested or available.
;
  if (strmid (filename, strlen(filename)-3) eq '.h5') then begin
    last = pc_read ('last', file=filename, datadir=datadir)
    step = pc_read ('step')
    labels = [ 'it' ]
    quantities = h5_content ('/')
    object = { it:lindgen(last/step+1)*step }
    num_quantities = n_elements (quantities)
    for pos = 0L, num_quantities-1 do begin
      label = quantities[pos]
      if (any (label eq [ '', 'it', 'last', 'step' ])) then continue
      labels = [ labels, label ]
      elements = h5_content (label)
      empty = double ? !Values.D_NaN : !Values.F_NaN
      maximum = last / step
      data = replicate (empty, maximum+1)
      for num = 0L, maximum do begin
        element = strtrim (num * step, 2)
        dataset = label + '/' + element
        if (any (element eq elements)) then data[num] = h5_read (dataset)
      end
      object = create_struct (object, label, data)
    end
    h5_close_file
    object = create_struct (object, { last:last, step:step })
    num = n_elements (labels)
    it = object.it
    if (tag_exists (object, 't')) then time = object.t
    if (tag_exists (object, 'dt')) then dt = object.dt
    return
  end
;
;  Initialize / set default returns for ALL variables.
;
  num=0L
  it=0L
  t=0.
  dt=0.
  cdt=0.
  urms=0.
  ekin=0.
  eth=0.
  rhom=0.
  ssm=0.
;
; Check for existence and read the data
;
  if (file_test(filename)) then begin
    fullfilename=filename
  endif else begin
    fullfilename=datadir+'/'+filename
  endelse
;
  if (not file_test(fullfilename)) then begin
    message, 'ERROR: cannot find file ' + fullfilename
    return
  end
;
;  Read header
;
  if ( not keyword_set(QUIET) ) THEN print, 'Reading ' + fullfilename + '...'
  get_lun, file
  openr, file, fullfilename
  line = ''
  repeat begin
    readf, file, line
    line = strtrim(line)
    hashpos = strpos(line,'#')
    hashpos2 = strpos(line,'%')
    if hashpos2 gt hashpos then hashpos=hashpos2
    ;; identify header line as / *#--/
    marker=strmid(line,hashpos+1,2)
  endrep until ((hashpos ge 0) and (stregex(marker,'[-a-zA-Z][-a-zA-Z]',/bool) or stregex(marker,'[a-zA-Z][a-zA-Z0-9_]',/bool)))
  point_lun,-file,fileposition
  close,file
  free_lun,file
;
;  Read table.
;
  newheader=line

  while (fileposition ne -1) do begin

    labels = parse_tsheader(newheader)
    ncols = n_elements(labels)
    newheader=['^#[-a-zA-Z_][-a-zA-Z_]','^#[a-zA-Z][a-zA-Z0-9_]']
    undefine, inds_posit & undefine, inds_compl
    data = input_table(fullfilename,double=double, stop_at=newheader, $
           fileposition=fileposition,verbose=verbose,inds_compl=inds_compl,inds_posit=inds_posit,sepminus=sepminus)

    nlabs=n_elements(labels) & intlabel_inds=[-1]  ; intlabels_inds contains indices of integer slots
    for i=0,nlabs-1 do $
      if strcmp(labels[i], 'it', /fold_case) then intlabel_inds=[i]   ; hardcoded for 'it'
;
;  If there are complex quantities in output
;  Replace the corresponding labels: <label> --> <label>_r <label>_i
;
    if is_defined(inds_compl) then begin
      for i=0,n_elements(inds_compl)-1 do begin

        ind = inds_compl[i]
        if ind eq n_elements(labels)-1 then $
          labels = [labels[0:ind-1],labels[ind]+'_r',labels[ind]+'_i'] $
        else $
          labels = [labels[0:ind-1],labels[ind]+'_r',labels[ind]+'_i',labels[ind+1:*]]

      endfor
      ncols += ninds
      
    endif
 
    if is_defined(inds_posit) then $
      for i=0,n_elements(inds_posit)-1 do begin

        ind = inds_posit[i]

        if strcmp(strtrim(labels[ind],2),'ix', /fold_case) then $
          intlabel_inds = [intlabel_inds,[ind,ind+1,ind+2,ind+3]] $  ; position indices/ranks to intlabel_inds
        else $
          intlabel_inds = [intlabel_inds,[ind+3]]                    ; only position ranks to intlabel_inds

        labels[ind:ind+3] = labels[ind-1]+'loc_'+labels[ind:ind+3]   ; position labels derived from adjacent
      endfor							     ; extremum label

    if ((size(data))[1] ne ncols) then $
      message, /INFO, 'Inconsistency: label number different from column number'
;
;  Merge read data into full data set.
;
    if not is_defined(full_labels) then begin

      ; If it's the first time just chunk the data into place
      full_labels=labels
      full_data=data
      if ((size(full_data))[0] eq 1) then $
          full_data=reform(full_data,n_elements(full_data),1)
      if ((size(full_data))[0] eq 0) then $
          full_data=reform([full_data],1,1)
      full_intlabel_inds=intlabel_inds

    end else begin

      col_index=intarr(ncols) 
      full_intlabel_inds=[-1]    ; for each subtable, full_intlabel_inds is build anew
      for i=0,ncols-1 do begin

        if (not in_list(labels[i],full_labels)) then begin  ; a label is new
          old_full_labels=full_labels
          old_ncols=n_elements(old_full_labels)
          full_labels=strarr(old_ncols+1)
          full_labels[0:old_ncols-1]=old_full_labels
          undefine, old_full_labels

          full_labels[old_ncols]=labels[i]  ; append new label to full_labels
          col_index[i]=old_ncols
        endif else $
          col_index[i]=list_idx(labels[i],full_labels)
        if (where(intlabel_inds eq i) ne -1) then full_intlabel_inds = [full_intlabel_inds,col_index[i]]
      endfor
         
      old_ncols=(size(full_data))[1]
      old_nrows=(size(full_data))[2]

      new_ncols=(size(full_labels))[1]
      new_nrows=old_nrows + (size(data))[2]
    
      old_full_data=full_data
      if (keyword_set(double)) then begin
        full_data = dblarr(new_ncols, new_nrows)
        full_data[*,*] = !VALUES.D_NAN
      endif else begin
        full_data = fltarr(new_ncols, new_nrows)
        full_data[*,*] = !VALUES.F_NAN
      endelse
    
      full_data[0:old_ncols-1,0:old_nrows-1] = old_full_data[0:old_ncols-1,0:old_nrows-1]
      undefine, old_full_data          ; Clear the allocated memory 
    
      for i=0,ncols-1 do $
        full_data[col_index[i],old_nrows:new_nrows-1]=data[i,*]

    endelse
  endwhile
;
;  If we wish to throw away the initial diagnostics line:
;
  if (keyword_set(trimfirst)) then full_data=full_data[*,1:*]

  if (movingaverage gt 0) then begin
    original_data=full_data
    sz=size(full_data)
    if (keyword_set(double)) then begin
      full_data = dblarr(sz[1],sz[2]-movingaverage+1)
      full_data[*,*] = 0D
    endif else begin
      full_data = fltarr(sz[1],sz[2]-movingaverage+1)
      full_data[*,*] = 0.
    endelse
    for i=0,sz[2]-movingaverage do begin
      for j=0,movingaverage-1 do $
        full_data[*,i]=full_data[*,i]+original_data[*,i+j]

      full_data[*,i]=full_data[*,i]/(1D*movingaverage)
    endfor
  endif
;
;  Make time monotonous and crop all variables accordingly.
;  
  if (monotone) then begin
    itt=where(full_labels eq 't') & itt = itt[0]
    if (itt eq -1) then begin
      print, 'Error while making time monotonous: '+ $
          'time variable was not found in time series.'
      print, 'Labels: ', full_labels
      stop
    endif
    ii=monotone_array(reform(full_data[itt,*]))
    ii=njump*ii[lindgen(n_elements(ii)/njump)]
  endif else $
    ii=njump*lindgen(n_elements(full_data[0,*])/njump)
;
;  Only read in first occurrence of a diagnostic variable.
;
  for i=0,n_elements(full_labels)-1 do begin
    if (n_elements(full_labels2) eq 0) then begin
      full_labels2=full_labels[i]
    endif else begin
      unique=total(full_labels[i] eq full_labels2,/integer)
      if (unique eq 0) then begin
        full_labels2=[full_labels2,full_labels[i]]
      endif else begin
        full_labels2=[full_labels2,full_labels[i]+'_cop'+strtrim(unique+1,2)]
        print, 'Warning: diagnostic variable '+full_labels[i]+' was found more than once in time_series.dat'
        print, '         copying to '+full_labels[i]+'_cop'+strtrim(unique+1,2)
      endelse
    endelse
  endfor
  full_labels=full_labels2
;
;  Assemble the data.
;
  ncols = n_elements(full_labels)
  cmd = 'object = {'            ; build a command to execute
  for i=0,ncols-1 do begin
    if (i eq 0) then pref=' ' else pref=', '
    if in_list(i,full_intlabel_inds) then begin  ; if item is actually integer
      cmd = cmd + pref + full_labels[i] $
                       + ': long(reform(full_data[' $
                       + strtrim(i,2) + ',ii]))'
    endif else begin
      cmd = cmd + pref + full_labels[i] $
                       + ': reform(full_data[' $
                       + strtrim(i,2) + ',ii])'
    endelse
  endfor
  cmd += '}'
;
  if (execute(cmd) ne 1) then $
      message, 'There was a problem executing <' + cmd + '>', /INFO
;
;  Unwrap any quantities that may have been separately requested from object.
;
  num = (size(data))[1]
  if (in_list('it',full_labels))   then it = object.it
  if (in_list('t',full_labels))    then time = object.t
  if (in_list('dt',full_labels))   then dt = object.dt
  if (in_list('dtc',full_labels))  then cdt = object.dtc
  if (in_list('urms',full_labels)) then urms = object.urms
  if (in_list('ekin',full_labels)) then ekin = object.ekin
  if (in_list('eth',full_labels))  then eth = object.eth
  if (in_list('rhom',full_labels)) then rhom = object.rhom
  if (in_list('ssm',full_labels))  then ssm = object.ssm
;
;  If requested print a summary.
;
  if (keyword_set(print)) then begin
    print, 'For GLOBAL calculation domain:'
    print, '    NO SUMMARY INFORMATION CONFIGURED - edit pc_read_ts.pro'
  endif
;
end
