library(data.table)
library(MASS)
library(dplyr)



# function to prepare library and observed data for method gen
# lib is assumed to be a DIANN-library-like dataframe with columns Precursor.Id, Precursor.Charge, IM, Precursor.Mz
prepare_data = function(lib, 
                        align=NULL, 
                        IM_range=c(0.75, 1.2),  # (0.85, 1.27) in diaPASEF 2308
                        mz_range=c(400, 1000),  # (475, 1000) in diaPASEF 2308
                        min_hits=100,           # min. number of hits per mz window (for pre-filtering)
                        IM_tol=0.05,            # minimum half the vertical width of the IM vs mz ion cloud
                        include_charges=c(2),   # which charges to include?
                        IM_quants=c(0.035,0.92),# IM quantiles where ion cloud should be cut off 
                        show_plot=T             # T = standalone, F = shiny 
)
{
  lib$selected = F
  if(!is.null(align)){
    joint = intersect(lib$Precursor.Id, align$Precursor.Id) # find common precursors   
    if(length(joint)<250) return(lib)
    IM_lib = lib$IM[match(joint,lib$Precursor.Id)] # get IMs
    IM_observed = align$IM[match(joint,align$Precursor.Id)] 
    robust = rlm(IM_observed~IM_lib) # fit linear model of m/z and IMS  to get coefficients (m and n)  
  
    # transform lib IM values to measured scale
    a = as.vector(robust$coefficients)[2] # slope
    b = as.vector(robust$coefficients)[1] # offset
    lib$IM = a * lib$IM + b 
  }
  
  # filter ion cloud globally by IM range and mz range
  lib[lib$IM >= IM_range[1] & lib$IM < IM_range[2] & 
              lib$Precursor.Mz >= mz_range[1] & lib$Precursor.Mz < mz_range[2] & 
              if(include_charges==T) T else lib$Precursor.Charge %in% include_charges,'selected'] = T
  
  
  # filter ion cloud locally (mz windows) by IM 
  n_mz_bins = 100  # split m/z span in n-1 bins (equally, like before)
  mz_ranges = seq(mz_range[1],mz_range[2],length=n_mz_bins)
  #mz_ranges = quantile(lib$Precursor.Mz, 0:n_mz_bins/n_mz_bins)
  
  for (m in 1:(length(mz_ranges)-1)) {  # cycle through mz windows
    mz_start = mz_ranges[m]
    mz_stop = mz_ranges[m+1]
    mz_selector = lib$Precursor.Mz >= mz_start & lib$Precursor.Mz < mz_stop
    IMs_this_mz = lib[mz_selector & lib$selected,'IM']  # IMs in this mz window
    
    if (length(IMs_this_mz) <= min_hits) {  # not enough precursors in this mz window
      lib[mz_selector,'selected'] = F  # remove precursors in this mz window
    } else {  # enough precursors in this mz windows
      IMs_this_mz = sort(IMs_this_mz)
      # define IM boundaries 
      low = max(IM_range[1], quantile(IMs_this_mz, IM_quants[1]), IMs_this_mz[round(min_hits/4)])
      high = min(IM_range[2], quantile(IMs_this_mz, IM_quants[2]), IMs_this_mz[length(IMs_this_mz) - round(min_hits/4) + 1])
      med = median(IMs_this_mz)
      # discard precursors in this mz window that are outside IM boundaries
      lib[mz_selector &  # ignore precursors outside this mz window
                  !((lib$IM >= low & lib$IM <= high) | abs(lib$IM - med) < (IM_tol/2)),'selected'] = F   # filter precursors in this mz window by their IM
    }
  }
  
  
  if(show_plot){
    plot(x=lib_$Precursor.Mz[seq(1, nrow(lib_),5)], y=lib_$IM[seq(1, nrow(lib_),5)], xlab='m/z', ylab='1/k0', 
         cex = 0.1, pch=16, col=scales::alpha(lib_$Precursor.Charge[seq(1, nrow(lib_),5)], 0.4), xlim = mz_range,ylim=IM_range)
    graphics::points(x=lib$Precursor.Mz[seq(1, nrow(lib),5)], y=lib$IM[seq(1, nrow(lib),5)], xlab='m/z', ylab='1/k0', 
                     cex = 0.1, col=scales::alpha(1,.4),xlim = mz_range,ylim=IM_range)
    legend('topleft', legend=c('selected', 'charge 2', 'charge 3'), pch=16, col=1:3, cex=0.7)
  }
  return(lib)
}



# function to determine IM and mz windows based on calibrated data
generate_windows2 = function(
  calib,               # precursors with calibrated IM   
  steps = 15,          # number of IM windows
  frames = 2,          # number of frames, i.e. number of mz windows per IM window
  overlap = 1,         # if multiple frames, number of overlapping segment boundaries; 
                       #   note: overlap < frames; unless overlap & frames = 1; overlap = 1 means no overlap
                       # split functionality is fulfilled by subcycle option
  subcycles = 1,       # number of different mz window sets per IM window, i.e. number of different mz borders between frames
  shuffle_subs = c('no', 'split', 'shuffle'),    # alter order of subcycles within cycle? no=original order, split=same behaviour as "split=1" before, "shuffle" = move around the mz range as much as possible
  repeats = 1,         # how many times each frame is repeated (directly in succession)
  ms1_dutycycle = 1/3, # MS1 duty cycle (fraction of total duty cycle)
  write_file = F,      # write method to file
  method_id = 'method_id',  # file name prefix
  mz_method = 'quantile'  # calculation of mz splitpoints (quantile or normal)
  
){
  if (frames == 1) {  # with 1-frame, splitting into subcycles makes no sense
    subcycles = 1
  }
  
  if (ms1_dutycycle > 1/2) stop('MS1 duty cycle must be <= 1/2')
  ms1_dutycycle.inv = round(1/ms1_dutycycle)  # ms1 duty cycle every n frames
  cycle_len = frames*subcycles*repeats  # total number of MS2 ramps per cycle
  
  if ((ms1_dutycycle.inv-1) %% frames*repeats != 0) cat('\nWARNING: if ms1_dutycycle is not 1/(1+n*frames*repeats), MS1 scans will be (partially) within subcycles. recommended ms1_dutycycle:', 
                                                        paste(paste0('1/',(1:cycle_len)[sapply(1:cycle_len, function(x) cycle_len%%x==0 & x%%(frames*repeats)==0 & (repeats%%x==0|x%%repeats==0))]+1), collapse=', ')) 
  if (cycle_len %% (ms1_dutycycle.inv-1) != 0 & (ms1_dutycycle.inv-1)<cycle_len) stop('ERROR: this combination of ms1_dutycycle, subcycles and frames will result in irregularly spaced MS1 scans. possible ms1_dutycycle: ', 
                                                    paste(paste0('1/',(1:cycle_len)[sapply(1:cycle_len, function(x) cycle_len%%x==0)]+1), collapse=', '))
  if ((ms1_dutycycle.inv-1)>cycle_len) {
    if ((ms1_dutycycle.inv-1) %% cycle_len != 0) stop(paste0('ERROR: MS1 duty cycle does not match, should be 1/(1+', cycle_len, '*n)')) else complete_repeats = (ms1_dutycycle.inv-1)/ cycle_len
  }
  
  if ((ms1_dutycycle.inv-1) %% repeats != 0 | (ms1_dutycycle.inv-1) < repeats) cat('\nWARNING: if ms1_dutycycle is not 1/(1+n*repeats), MS1 scans will be between repeated frames.') 
  
  if (overlap > 1 & overlap >= frames) stop("ERROR: overlap must be < frames or 1")
  
  IM_range = range(calib$IM)  # new IM range after filtering
  mz_range = range(calib$Precursor.Mz)  # new mz range after filtering
  
  IM_delta = diff(IM_range)
  mz_delta = diff(mz_range)
  
  IM_step = IM_delta / steps  # IM dimension step size 
  mz_step = mz_delta / steps  # 
  
  
  wins = list()  # hold window parameters

  # precursor count per IM step
  sapply(IM_range[1] + 1:steps*IM_step, function(x) calib$Precursor.Mz[calib$IM >= (x-IM_step) & calib$IM < x] %>% length)
  
  for (step in steps:1) {  # cycle through steps from high to low (1/K0)
    im.range = range(IM_range[1] + (step - 1) * IM_step, IM_range[1] + step * IM_step)  # define IM range
    #im.range = quantile(calib$IM[calib$IM>=IM_range[1] & calib$IM<=IM_range[2]], c((step-1)/steps, step/steps))
    mz.range = range(calib$Precursor.Mz[calib$IM>=im.range[1] & calib$IM < im.range[2]])  # define m/z range based on detected precursors
    
    # calculate number of segments (m/z split points per IM window)
    segments = (overlap - 1 + frames)   
    segments = (segments - 1) * subcycles + 1
    q.step = 1.0 / segments  # quantile steps for variable mz splitpoint
    
    # approximating distribution of mz values in this IM region with normal distribution, using med as mean and quartiles*1.5 as sd
    mz_im_window = calib$Precursor.Mz[calib$IM >= im.range[1] & calib$IM < im.range[2]]  # mz values in this IM window
    med = median(mz_im_window)  # mz quantiles in this IM window 
    q1 = quantile(mz_im_window, 0.25)
    q3 = quantile(mz_im_window, 0.75)
    delta = q3 - q1  # spread of mz values in this IM region
    sigma.l = 1.48258 * (med - q1) 
    sigma.r = 1.48258 * (q3 - med) 
    
    # define mz splitpoints / borders for this IM range
    if(mz_method=='normal'){
      points = rep(NA, segments + 1)  
      points[1] = mz.range[1]   # start of first segment
      points[segments + 1] = mz.range[2]  # end of last segment
      for (i in 2:segments) {  # get borders of middle segments
        q = (i - 1) * q.step  # this quantile
        
        if (q == 0) points[i] = min(mz_im_window)  # minimum mz in this IM window
        if (q == 1) points[i] = max(mz_im_window)  # maximum mz in this IM window
        if (q > 0 & q < 1) {
          if (q < 0.5) {
            pos = qnorm(q, mean = med, sd = sigma.l)
          } else {
            pos = qnorm(q, mean = med, sd = sigma.r)
          }
          points[i] = pos
        }
      }  # end for (i in 2:segments)
      points = sort(points)
    } else if(mz_method=='quantile'){
      points = quantile(mz_im_window, 0:segments/segments)
    }

    # create mz windows
    cid = 0
    for (sub.cycle in 1:subcycles) {  # iterate through mz splitpoints
      cid = cid + 1
      if (frames > 1){
      #              left border                      variable center border                                         right border 
        sub.points = c(points[1], points[(1:((segments - 1) / subcycles)) * subcycles - subcycles + sub.cycle + 1], points[segments + 1])
        #cid = cid + 1 !!!
      } else {
        sub.points = c(points[1], points[segments + 1])
      }

      for (f in 1:frames) {
        wins[[length(wins) + 1]] = c(cid, im.range[1], im.range[2], sub.points[f], sub.points[f + overlap], f)
      }
    }
  }
  
  # reordering of subcycles
  if (!shuffle_subs[1] %in% c('split', 'shuffle') | subcycles<4) shuffle_subs = 'no'
  
  if(shuffle_subs[1]=='shuffle'){
    if(subcycles>23) stop('shuffle only up to 23 subcycles')
    reorder_vectors = list(1, # 1
                           1:2, #2
                           1:3, #3
                           c(1,3,2,4), #4 
                           c(1,3,5,2,4), # 5
                           c(1,3,6,4,2,5), # 6 
                           c(1,5,2,6,3,7,4), # 7
                           c(1,4,7,5,2,8,3,6), # 8
                           c(1,6,2,7,3,8,4,9,5), # 9
                           c(1,6,2,9,5,10,4,8,3,7), # 10
                           c(1,7,2,8,3,9,4,10,5,11,6), # 11
                           c(1,6,11,4,9,2,8,3,10,5,12,7), # 12
                           c(1,8,2,9,3,10,4,11,5,12,6,13,7), # 13
                           c(1,12,4,10,5,11,14,6,13,8,3,9,2,7), # 14
                           c(1,9,2,10,3,11,4,12,5,13,6,14,7,15,8), # 15
                           c(1,7,12,3,13,9,16,6,14,4,10,2,11,5,15,8), # 16
                           c(1,10,2,11,3,12,4,13,5,14,6,15,7,16,8,17,9), # 17
                           c(1,11,18,10,17,5,13,4,12,3,15,9,2,7,16,8,14,6), # 18
                           c(1,11,2,12,3,13,4,14,5,15,6,16,7,17,8,18,9,19,10), # 19
                           c(1,14,3,20,4,11,6,16,2,17,9,19,10,15,5,18,8,13,7,12), #20 
                           c(1,12,2,13,3,14,4,15,5,16,6,17,7,18,8,19,9,20,10,21,11), # 21
                           c(1,12,22,13,6,11,3,20,8,14,23,17,9,19,4,18,2,15,5,21,7,16), # 22
                           c(1,13,2,14,3,15,4,16,5,17,6,18,7,19,8,20,9,21,10,22,11,23,12) # 23
                           )
  } else if(shuffle_subs[1]=='split'){
    reorder_vectors = list()
    reorder_vectors[[subcycles]] = c(sequence(ceiling(subcycles/2), by=2), sequence(floor(subcycles/2), by=2)+1)
  }
  
  if(shuffle_subs[1] %in% c('split', 'shuffle')){
    reo = reorder_vectors[[subcycles]]
    wins = sapply(wins, function(w) {
      w[1] = which(reo==w[1])
      w
    }, simplify=F)
  }
  
  
  # Convert dataframe to table for easy import into TIMS/OTOF Control
  # turn window list into table
  tbl = as.data.frame(do.call(rbind, wins))
  for(i in 2:3) tbl[,i] = signif(tbl[,i], 5)
  for(i in 4:5) tbl[,i] = round(tbl[,i], 2)
  
  mzlimit = 300
  if(max(tbl[,5] - tbl[,4])>mzlimit){
    cat(paste('\nOne or multiple mz windows were larger than',mzlimit,'mz and were truncated.'))
    tbl[(tbl[,5] - tbl[,4])>mzlimit,4:5] = apply(tbl[(tbl[,5] - tbl[,4])>mzlimit,4:5], 1, function(x) mean(x) +(-0.5:0.5)*mzlimit) %>% t
  }
  
  tbl = cbind('PASEF', tbl[,1:5], '-', tbl[,6])
  colnames(tbl) = c("#MS Type","Cycle Id","Start IM [1/K0]","End IM [1/K0]","Start Mass [m/z]","End Mass [m/z]","CE [eV]", "Frame Id")
 
  tbl = tbl[order(as.integer(tbl[,2]), as.integer(tbl[,8])),]
  # repeat entire method to get desired MS1 duty cycle
  if((ms1_dutycycle.inv-1)>cycle_len){
    tbl_ = tbl
    for (j in 2:complete_repeats){
      tbl_$`Cycle Id` = j
      tbl = rbind(tbl, tbl_)
    }
  }
  # fix cycle numbering (each subcycle needs its own cycle id)
  tbl$`Cycle Id` = frames*(tbl$`Cycle Id`-1) + tbl$`Frame Id`
  
  # repeats
  final = tbl[tbl[,2] == '0',]
  cycle = 0
  for (i in sort(unique(as.integer(tbl$`Cycle Id`)))) {
    if (i != 0 | (i==0 & subcycles==1 & repeats>1)) {
      x = tbl[as.integer(tbl[,2]) == i,]
      for (j in 1:repeats) {
        cycle = cycle + 1
        x[,2] = rep(cycle,nrow(x))
        final = rbind(final, x)
      }
    }
  }

  # insert MS1 scans
  ms1_interval = (ms1_dutycycle.inv - 1)*steps
  ms1_positions = ms1_interval*0:((nrow(final)%/%ms1_interval)-1)  # before this one, MS1 is inserted
  cat('\ninserting MS1 scans at ', ms1_positions)
  template = final[1,3:8]
  template[,] = '-'
  for(i in seq_along(ms1_positions)){
    final = rbind(final[0:(ms1_positions[i]-1+i),], 
                  cbind('#MS Type'='MS1', 'Cycle Id'=final[ms1_positions[i]+i,'Cycle Id']-.5, template),
                  final[(ms1_positions[i]+i):nrow(final),])
  }
  # reindex subcycles to include MS1
  final$`Cycle Id` = as.numeric(as.factor(final$`Cycle Id`))-1
  
  if(write_file){
    fname = paste0(method_id,"_fr",frames,"_ov",overlap,"_st",steps,"_reord-",shuffle_subs[1],"_rep",repeats,"_sub",subcycles,"_MS1d", signif(ms1_dutycycle, 2), ".txt")
    write.table(final[,-8], fname, sep=',',quote=F,row.names=F)
    cat('\nwritten to ', fname, '\n')
  }
  rownames(final) = NULL
  final
}



# visualisation function (makes two plots)
plot_from_df2 = function(df, calib=NULL, main='', ramptime=NULL, show_charge=F){
  df_out = df
  skiplines = max(1,round(nrow(calib)/25000))
  if(is.null(calib)) {
    plot(NA, xlim=c(min(as.numeric(df$`Start Mass [m/z]`), na.rm=T), max(as.numeric(df$`End Mass [m/z]`), na.rm=T)), 
             ylim=c(min(as.numeric(df$`Start IM [1/K0]`), na.rm=T), max(as.numeric(df$`End IM [1/K0]`), na.rm=T)),
         main='slicePASEF window sequence', xlab='m/z', ylab='1/k0', )
  } else {
    plot(x=calib$Precursor.Mz[seq(1, nrow(calib), skiplines)], y=calib$IM[seq(1, nrow(calib), skiplines)], xlab='m/z', ylab='1/k0', cex = 0.1, 
         col=if(show_charge & 'Precursor.Charge'%in%colnames(calib)) scales::alpha(calib$Precursor.Charge[seq(1, nrow(calib), skiplines)]+1, 0.2) else '#00000014', 
         xlim=range(calib$Precursor.Mz), ylim=range(calib$IM), main=paste(main, 'slicePASEF window sequence'))
  }
  df_2 = df  # copy for plot 2
  df = df[df$`#MS Type`=='PASEF',]
  df$`Cycle Id` = as.numeric(as.factor(df$`Cycle Id`))
  nsteps = sum(df$`Cycle Id`==1)
  
  # get number of repeats (exactly identical mz windows)
  if (length(unique(df$`Cycle Id`))==1) {
    nrepeats = 1
  } else {
    is.equal = T
    n = 1
    while(is.equal & length(unique(df$`Cycle Id`))>1){
      nrepeats = n-1
      is.equal = all(df[df$`Cycle Id`==n,'Start Mass [m/z]'] == df[df$`Cycle Id`==1,'Start Mass [m/z]']) & length(df[df$`Cycle Id`==n,'Start Mass [m/z]'])>0
      n = n+1
    }
  }
  
  
  nframes = diff(which(df[1,5]==c(df[,5], df[1,5]))[c(1, 1+nrepeats)])/nsteps/nrepeats 
  nsubcycles = nrow(df)/nframes/nsteps/nrepeats
  df$`Frame Id` = rep(1:nframes, each=nsteps)
  df$stepnr = 1:nsteps
  # fix numbering
  
  # draw IM boundaries
  for(i in c(2:6,8)) df[,i] = as.numeric(df[,i])
  # get IM windows
  IM_windows = unique(unlist(df[,3:4])) 
  abline(h=IM_windows, lty=2, col=8)
  
  cat(paste0('\n', length(IM_windows)-1, ' IM windows\n'))
  cat(nframes, 'frames\n')
  cat(nsubcycles, 'subcycles\n')
  cat(nrepeats, 'repeats\n')
  
  
  vert_increment_nr = nframes*nsubcycles*nrepeats
  vertical_position_quantiles = 1-(1:vert_increment_nr/vert_increment_nr-1/(2*vert_increment_nr))
  
  # draw subcycles
  for(cyc in 1:nsubcycles){
    # draw all frames of this subcycle
    for (fr in 1:nframes){
      # draw repeats of this frame
      for (rep in 1:nrepeats){
        cycle_id = (cyc-1)*nframes*nrepeats+(fr-1)*nrepeats+rep
        df_ = df[df$`Cycle Id`==cycle_id,2:6]
        apply(df_, 1, function(x) {
          vpos = quantile(x[c('Start IM [1/K0]', 'End IM [1/K0]')], vertical_position_quantiles[cycle_id])
          arrows(x['Start Mass [m/z]'], vpos, x['End Mass [m/z]'], vpos, length=0.025, angle=90, col=cyc, code=3)
        })
      }
    }
  }
  legend('topleft', title='subcycle', legend=1:nsubcycles, col=1:nsubcycles, lty=1, cex=0.8)
  if (show_charge) legend('bottomright', legend=sort(unique(calib$Precursor.Charge)), title='charge', pch=15, col=1+sort(unique(calib$Precursor.Charge)), cex=0.8, bg='white')
  
  # figure 2
  df_ = df_2[!duplicated(df_2$`Cycle Id`),]
  if(!'Frame Id' %in% names(df_)) df_[df_$`#MS Type`=='PASEF','Frame Id'] = df[!duplicated(df$`Cycle Id`),'Frame Id']
  
  plot(df_[!df_[,1]=='MS1','Cycle Id'], rep(2, sum(df_$`#MS Type`!='MS1')), xlab='Ramp #', ylab='MS level', pch=16, 
       xlim=c(0,nrow(df_)*1.1), ylim=c(.8,2.2), col=rep(1:8, each=nrepeats*nframes), xaxt='n', yaxt='n', main='DIA cycle sequence')
  points(df_[df_$`#MS Type`=='MS1','Cycle Id'], rep(1, sum(df_$`#MS Type`=='MS1')), pch=15)
  legend('right', title='subcycle', legend=1:nsubcycles, col=1:nsubcycles, pch=16, cex=0.8, xpd=T)
  abline(v=nrow(df_), col=8, lty=2)
  text(x=df_[!df_[,1]=='MS1','Cycle Id'], y=rep(2, sum(df_$`#MS Type`!='MS1')), label=paste0('frame ', df_[!df_[,1]=='MS1','Frame Id']), srt=-90, cex=0.6, adj=c(-.3,.5))
  if(!is.null(ramptime)) {
    axis(side=3, at=0:nrow(df_), labels=0:nrow(df_)*ramptime, las=2, cex.axis=0.8)
    mtext(paste0("                    time [seconds]        (ramp time=", ramptime, " s)"), side=3, line=3)
  }
  axis(side=1, at=0:max(df_[!df_[,1]=='MS1','Cycle Id']+1), labels=0:max(df_[!df_[,1]=='MS1','Cycle Id']+1))
  axis(side=2, at=1:2, labels=1:2)
  
  
  invisible(df_out)
}


# function to simulate how the peaks would look like using method df
simulate_peak = function(df, fwhm=3, ramptime=0.1, precursor_mz=700, precursor_im=1){
  nsteps = sum(df$`Cycle Id`==1)
  df_ = df[df$`#MS Type`=='PASEF',]
  df_$`Cycle Id` = as.numeric(as.factor(df_$`Cycle Id`))
  nsteps = sum(df_$`Cycle Id`==1)
  
  # get number of repeats, frames, subcycles 
  if (length(unique(df$`Cycle Id`))==1) {
    nrepeats = 1
  } else {
    is.equal = T
    n = 1
    while(is.equal & length(unique(df$`Cycle Id`))>1){
      nrepeats = n-1
      is.equal = all(df[df$`Cycle Id`==n,'Start Mass [m/z]'] == df[df$`Cycle Id`==1,'Start Mass [m/z]']) & length(df[df$`Cycle Id`==n,'Start Mass [m/z]'])>0
      n = n+1
    }
  }
  
  if (length(unique(df$`Cycle Id`))==1) nrepeats = 1
  nframes = diff(which(df_[1,5]==c(df_[,5], df_[1,5]))[c(1, 1+nrepeats)])/nsteps/nrepeats 
  nsubcycles = nrow(df_)/nframes/nsteps/nrepeats
  
  len = max(df$`Cycle Id`+1)*ramptime  # length (seconds) of method
  df[df$`#MS Type`=='MS1', 3:6] = 0
  df[df$`#MS Type`=='PASEF', 'Step ID'] = 1:max(table(df$`Cycle Id`))
  df$time = df$`Cycle Id`*ramptime+df$`Step ID`/max(table(df$`Cycle Id`))*ramptime
  for(i in c(2:6,8)) df[,i] = as.numeric(df[,i])
  
  # get MS1 times
  im_range = c(min(df[df$`Start IM [1/K0]`>0, 'Start IM [1/K0]']), max(df$`End IM [1/K0]`))
  df_ms1 = df[df$`#MS Type`=="MS1",]
  df_ms1$time = ramptime * (df_ms1$`Cycle Id` + (precursor_im - im_range[1])/diff(im_range))
  ms1_times = as.numeric(sapply(-10:10, function(x) x*len+df_ms1$time))
  
  
  df__ = df[df$`Start Mass [m/z]`<=precursor_mz & df$`End Mass [m/z]`>=precursor_mz & 
       df$`Start IM [1/K0]`<=precursor_im & df$`End IM [1/K0]`>=precursor_im,]
  ms2_times = as.numeric(sapply(-10:10, function(x) x*len+df__$time))
  
  sigma = fwhm / (2 * sqrt(2 * log(2)))
  
  curve(dnorm(x, mean = 0, sd = sigma)*sigma*sqrt(2*pi), from=-3*sigma, to=3*sigma,
        xlab="time [s]", ylab="intensity", main="chromatogram", col=NA)
  matplot(ms1_times, dnorm(ms1_times, sd=sigma)*sigma*sqrt(2*pi), type='b', col=1, lty=1, pch=15, add=T)
  #matplot(ms2_times, dnorm(ms2_times, sd=sigma)*sigma*sqrt(2*pi), type='b', col=1:8, lty=1, pch=15, add=T)
  #curve(dnorm(x, mean = 0, sd = sigma)*sigma*sqrt(2*pi), from=-4*sigma, to=4*sigma,
  #      xlab="time", ylab="intensity", main="chromatogram", col=NA, xlim=c(0,2))
  lines(ms2_times, dnorm(ms2_times, sd=sigma)*sigma*sqrt(2*pi), type='h', col=rep(1:nsubcycles, each=nrepeats), lty=1, pch=16, lwd=2)
  lines(ms2_times, dnorm(ms2_times, sd=sigma)*sigma*sqrt(2*pi), type='l', col=scales::alpha(1, 0.1), lty=2, lwd=1)
  legend('topright', legend=c('MS1', paste0('sub',1:nsubcycles)), cex=0.7, col=c(1,1:nsubcycles), pch=c(15, rep(NA, nsubcycles)), lty=c(NA, rep(1, nsubcycles)))
  legend('topleft', legend=c(paste0('mz=', precursor_mz), paste0('IM=', precursor_im), paste0('FWHM=', fwhm,' s'), paste0('ramp=', ramptime, ' s')), cex=0.7)
}


