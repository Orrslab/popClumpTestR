#' @title calc_ses_fits
#'  
#' @description
#' 
#'    Check fit of SES ~ CSS, per DFR. No usage insoforth, but might help with quantitatively looking for patterns later on.
#'
#' @param data the resultant heatmap data, after SES has been appended to it.
#' @param ses.cname Default=NULL, the ses colname(s) you want to check the fit for. If NULL, all columns ending with '.SES' are used.
#' @param wanted_ds Default=NULL, which levels of DFR to fit. If NULL, all levels in data are used.
#' 
#' @return one dataframe of both the GAM and LM fits, with a row per quantification method (column stat) and dfr,
#'          using the default models of ggplot. The GAM basis size (k) is lowered when there are
#'          fewer than 10 unique css values, and a dfr with fewer than 3 is skipped with a warning.
#'
#' @export

calc_ses_fits <- function(data, ses.cname = NULL, wanted_ds = NULL) {
  if(is.null(ses.cname)){
    ses.cname <- grep('\\.SES$', colnames(data), value = TRUE)
    if(length(ses.cname)==0){
      stop('No .SES columns in data - run append_ses first')
    }
  }
  
  if(!is.null(wanted_ds)){
    data <- data[data$dfr %in% wanted_ds,]
    if(nrow(data)==0){
      stop('None of wanted_ds exist in the dfr column of data')
    }
  }
  
  # more than one column - fit each one separately, and stack to one dataframe
  if(length(ses.cname)>1){
    return(do.call(rbind, lapply(ses.cname, function(x) { calc_ses_fits(data, x) })))
  }
  
  fits <- lapply(sort(unique(data$dfr)), function(d) {
    sub <- data.frame(x = data$css[data$dfr == d], y = data[data$dfr == d, ses.cname])
    n.css <- length(unique(sub$x))
    if(n.css < 3){ # the gam needs at least 3 unique css values
      warning(paste0('Skipping dfr=', d, ' for ', ses.cname, ' - only ', n.css, ' unique css value(s), need at least 3'), call. = FALSE)
      return(NULL)
    }
    k <- min(10, n.css) # 10 is the mgcv default, but k can't exceed the number of unique css values
    lm.sum <- summary(lm(y ~ x, data = sub))
    gam.sum <- mgcv::summary.gam(mgcv::gam(y ~ s(x, bs = 'cs', k = k), data = sub, method = 'REML'))
    data.frame(stat = ses.cname, dfr = d,
               lm.slope = lm.sum$coefficients['x', 'Estimate'],
               lm.p.val = lm.sum$coefficients['x', 'Pr(>|t|)'],
               lm.r2 = lm.sum$r.squared,
               gam.edf = gam.sum$s.table[1, 'edf'], # a gam has no single slope. edf ~ 1 is a line, higher is more curved
               gam.p.val = gam.sum$s.table[1, 'p-value'],
               gam.r2.adj = gam.sum$r.sq)
  })
  return(do.call(rbind, fits))
}


#' @title append_ses
#'  
#' @description
#' 
#'    Append SES data per quantification method. The SES is calculated not on the data given in heatmap.data,
#'    but rather using the lrpd.data for that method, calculated on the large random populations. The thought
#'    process is that we expect a quantification method to have SES>1.96 for high DFRs and high CSS, and very low
#'    SES << -1.96 once low CSS are reached, as the method will have a harder time differentiating.
#'    \deqn{SES = \frac{x - \mu}{\sigma}}{SES = (x - mu) / sigma}
#'    where \eqn{\mu}{mu} and \eqn{\sigma}{sigma} are the mean and standard deviation of that quantification method
#'    in the large random populations in the lrpd.data.
#'
#' @param heatmap.data resultant data of simulate_population_remove_from_original_for_smaller_pops on one or more quantification methods.
#' @param lrpd.data resultant data of generate_large_randomlike_population_distribution on one or more quantification methods
#' 
#' @return heatmap.data with an additional SES column per quantification method (name + '.SES'). Columns that do not
#'          exist in lrpd.data are skipped with a warning.
#'
#' @export
append_ses <- function(heatmap.data, lrpd.data) { 
  for(i in 3:ncol(heatmap.data)){
    cname <- colnames(heatmap.data)[i]
    if(grepl('.SES',cname)){
      next
    }
    if(!cname %in% colnames(lrpd.data)){
      warning(paste0('Skipping column ', cname, ' - does not exist in lrpd.data, so SES cannot be calculated'), call. = FALSE)
      next
    }
    ses.cname <- paste0(cname,'.SES')
    heatmap.data[ses.cname] <- (heatmap.data[,cname] - mean(lrpd.data[,cname]))/sd(lrpd.data[,cname])
    
  }
  return(heatmap.data)
}

#' @title plot_ses
#'
#' @description
#'
#'    Outputs smoothed plots (via ggplot2) of the SES vs. the Current Sample Size (CSS) for each quantification method,
#'    with a line for each level of Deviation From Random (DFR).
#'
#' @param heatmap.data dataframe returned from append_ses. Every column ending with '.SES' is plotted.
#' @param wanted_ds Default=NULL, which levels of DFR to display. If NULL, all levels in heatmap.data are displayed.
#' @param doGam Default=TRUE, output a plot with a GAM fit per DFR for each quantification method. The basis size (k) is lowered
#'              when there are fewer than 10 unique css values, and with fewer than 3 the GAM plots are skipped with a warning.
#' @param doLm Default=TRUE, output a plot with a linear fit per DFR for each quantification method.
#' @param with.hlines Default=TRUE, if to add dashed horizontal lines at the standard SES cutoffs of -1.96 and 1.96.
#' @param vlines Default=c(), vector of CSS values at which to add vertical lines. If empty, none are added.
#' @param max.missing Default=0, ratio (0-1) of missing SES values above which a CSS is marked as unreliable, with a gray band behind
#'              the plot. A CSS is marked if any of the displayed DFRs is above this ratio. The default marks any CSS with missing
#'              values, and 1 never marks. Note that the fits still use all of the non-missing values, also in the gray band.
#'
#' @return list of the ggplot2 plots, ordered by quantification method. If both doGam and doLm are TRUE, the GAM plot of
#'          each method is followed by its linear plot.
#'
#' @export
plot_ses <- function(heatmap.data, wanted_ds = NULL, doGam = TRUE, doLm = TRUE, with.hlines = TRUE, vlines = c(), max.missing = 0) {
  ret <- list()
  
  ses.cnames <- grep('\\.SES$', colnames(heatmap.data), value = TRUE)
  if(length(ses.cnames)==0){
    stop('No .SES columns in heatmap.data - run append_ses first')
  }
  
  if(!is.null(wanted_ds)){
    heatmap.data <- heatmap.data[heatmap.data$dfr %in% wanted_ds,]
    if(nrow(heatmap.data)==0){
      stop('None of wanted_ds exist in the dfr column of heatmap.data')
    }
  }
  
  if(doGam){
    # same k for all dfrs, so limited by the dfr with the fewest unique css values
    k <- min(10, tapply(heatmap.data$css, heatmap.data$dfr, function(x) { length(unique(x)) }))
    if(k < 3){ # the gam needs at least 3 unique css values
      warning('Skipping GAM plots - need at least 3 unique css values for every dfr', call. = FALSE)
      doGam <- FALSE
    }
  }
  
  # added after the smooths, so that the lines are drawn on top of them
  ref.lines <- list()
  if(with.hlines){
    ref.lines <- append(ref.lines, list(ggplot2::geom_hline(yintercept = 1.96*c(-1,1), linetype='dashed')))
  }
  if(length(vlines)>0){
    ref.lines <- append(ref.lines, list(ggplot2::geom_vline(xintercept = vlines)))
  }
  
  css.vals <- sort(unique(heatmap.data$css))
  half.step <- ifelse(length(css.vals)>1, min(diff(css.vals))/2, 0.5)
  
  for(ses.cname in ses.cnames){
    pretty.name <- get_pretty_name(sub('\\.SES$', '', ses.cname))
    
    base.plt <- ggplot2::ggplot(heatmap.data, ggplot2::aes(x=css, y=.data[[ses.cname]], col=dfr, group=dfr)) +
      ggplot2::scale_color_gradient(low='yellow', high='red') +
      ggplot2::labs(x='Current Sample Size (CSS)', y='SES', color='Deviation From Random (DFR)') +
      ggplot2::theme_classic() + get_special_theme()
    
    # rows are dfr, columns are css (sorted, same as css.vals)
    missing.ratio <- tapply(is.na(heatmap.data[[ses.cname]]), list(heatmap.data$dfr, heatmap.data$css), mean)
    unreliable <- apply(missing.ratio, 2, max, na.rm = TRUE) > max.missing
    if(any(unreliable)){
      # one band per run of consecutive unreliable css values
      runs <- rle(as.vector(unreliable))
      ends <- cumsum(runs$lengths)
      starts <- ends - runs$lengths + 1
      bands <- data.frame(xmin = css.vals[starts[runs$values]] - half.step, xmax = css.vals[ends[runs$values]] + half.step)
      # added before the smooths, so that it is drawn behind them
      base.plt <- base.plt + 
        ggplot2::geom_rect(data = bands, ggplot2::aes(xmin=xmin, xmax=xmax, ymin=-Inf, ymax=Inf), fill='gray85', inherit.aes = FALSE) +
        ggplot2::labs(caption = ifelse(max.missing==0, 'Gray: some simulations have no value', 
                                       paste0('Gray: over ', 100*max.missing, '% of simulations have no value')))
    }
    
    if(doGam){
      plt <- base.plt + ggplot2::geom_smooth(method = 'gam', formula = y ~ s(x, bs = 'cs', k = k), method.args = list(method = 'REML')) + ref.lines +
        ggplot2::labs(title=paste(pretty.name, '- GAM'))
      ret <- append(ret,list(plt))
    }
    if(doLm){
      plt <- base.plt + ggplot2::geom_smooth(method = 'lm', formula = y ~ x) + ref.lines +
        ggplot2::labs(title=paste(pretty.name, '- LM'))
      ret <- append(ret,list(plt))
    }
  }
  return(ret)
}
