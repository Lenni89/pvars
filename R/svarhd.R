

#' @title Historical Decomposition for SVAR Models
#' @description Calculates the historical decomposition of an identified SVAR model, 
#'   where the components of the HD add up exactly to the observed time series. 
#'   Respects SVAR models of cases \eqn{S \neq K}, i.e. partially identified or excess shocks, too. 
#'   In the case of unit roots, the initial state persists in the nonstationary time series over time.
#'
#' @param x SVAR object of class '\code{id}' or any other
#'   that will be \link[=as.varx]{coerced} to ('\code{id}', '\code{varx}'). 
#'   Since the HD requires orthogonal shocks, reduced-form VAR objects 
#'   of class '\code{varx}' without identification will be rejected.
#' @param ... Currently not used.
#'
#' @return A list of class '\code{svarhd}' holding
#' \item{HD}{Array of dimension \eqn{(K \times C \times T)} holding the cumulative
#'   effects of the \eqn{C} components on each of the \eqn{K} variables in each period.}
#' \item{y}{Matrix of dimension \eqn{(K \times T)} holding the observed series,
#'   which is equal to the sum of all components.}
#' \item{shock}{Matrix of dimension \eqn{(S \times T)} holding the recovered
#'   structural shocks \eqn{\hat{\epsilon}_t}.}
#' \item{time}{Vector of the \eqn{T} periods, as time if the input is a '\code{ts}' object.}
#'
#' @references Burbidge, J., and Harrison, A. (1984):
#'   "Testing for the Effects of Oil-Price Rises using Vector Autoregressions",
#'   \emph{International Economic Review}, 25, pp. 459-484.
#' @references Kilian, L., and Luetkepohl, H. (2017):
#'   \emph{Structural Vector Autoregressive Analysis},
#'   Cambridge University Press.
#'
#' @seealso \code{\link[svars]{hd}} in \strong{svars} for the HD as in 
#'   Kilian and Luetkepohl (2017, Ch.4.3), i.e. without the initial 
#'   state and with respect to the demeaned time series.
#'
#' @examples
#' data("USA")
#' R.vars = vars::VAR(USA, p=2, type="const")
#' R.svar = svars::id.chol(R.vars)
#' 
#' # calculate and plot the HD #
#' R.hd = hd.exact(R.svar)
#' print(R.hd)
#' plot(R.hd)
#' plot(R.hd, type="bars", selection=list(2))
#' plot(R.hd, type="areas", dtr=FALSE)
#' plot(R.hd, type="steps", dtr=FALSE)
#'
#' @export
#'
hd.exact <- function(x, ...){
  # define and check
  x = as.varx(x)
  if(!inherits(x, "id")){
    stop("The HD requires orthogonal shocks. Please identify the SVAR model first, ",
         "e.g. by 'id.iv', 'id.grt', or 'svars::id.chol'.")
  }
  A = x$A
  B = x$B
  dim_p = x$dim_p
  dim_K = nrow(A)
  dim_S = ncol(B)
  dim_T = ncol(x$resid)      # number of periods without presample
  n.pre = ncol(x$y) - dim_T  # number of presample observations
  idx_t = n.pre + 1:dim_T    # sample periods in 'y'
  
  # deterministic regressors aligned to the sample periods
  if(!is.null(x$D)){
    D = x$D[ , idx_t, drop=FALSE]
  }else{
    D2 = if( is.null(x$D2) ){ NULL }else{ x$D2[ , idx_t,   drop=FALSE] }
    D1 = if( is.null(x$D1) ){ NULL }else{ x$D1[ , idx_t-1, drop=FALSE] }  # restricted terms enter with 'y_{t-1}'
    D  = rbind(D2, D1, matrix(0, nrow=0, ncol=dim_T))
  }
  dim_n = nrow(D)  # number of deterministic terms
  
  # names for variables, for shocks, and for the HD components
  names_k = if( !is.null(rownames(A)) ){ rownames(A) }else{ paste0("y[ ", 1:dim_K, " ]") }
  names_s = if( !is.null(colnames(B)) ){ colnames(B) }else{ paste0("epsilon[ ", 1:dim_S, " ]") }
  names_c = c(names_s, "unidentified", "initial", "deterministic")
  dimnames(B) = list(names_k, names_s)
  
  # residual covariance matrix, as in fevd.varx()
  if(dim_S >= dim_K){
    Ucov = tcrossprod(B)  # model-implied
  }else{
    cov_u = if( is.null(x$args_id$cov_u) ){ "SIGMA" }else{ x$args_id$cov_u }
    Ucov  = x[[cov_u]]    # estimate used for the partial identification of B
  }
  
  # impulses of all components, not only shocks
  shock = t(B) %*% solve(Ucov, x$resid)  #  S x T structural shocks, equals B^-{1} resid if S = K
  ar_UC = array(0, dim=c(dim_K, dim_S+3, dim_T), dimnames=list(names_k, names_c, NULL))  # K x C x T
  for(s in 1:dim_S){
    ar_UC[ , s, ] = outer(B[ , s], shock[s, ])  # K x 1 x T for each of the S shocks
  }
  ar_UC[ , "unidentified", ] = x$resid - B %*% shock  # unidentified remainder of the residuals, zero matrix if S >= K
  ar_UC[ , "deterministic",] = A[ , seq_len(dim_n), drop=FALSE] %*% D  # zero matrix if dim_n = 0
  for( h in seq_len(dim_p) ){  # initial state is non-zero for the first 'dim_p' periods only
    idx_a = dim_n + dim_K*(h-1) + 1:(dim_K*(dim_p-h+1))  # slope columns of lags 'h' to 'dim_p'
    ar_UC[ , "initial", h] = A[ , idx_a, drop=FALSE] %*% c(x$y[ , n.pre - (0:(dim_p-h)), drop=FALSE])
  }
  idx_c = c(rep(TRUE, dim_S), (dim_S < dim_K), TRUE, (dim_n > 0))  # drop absent components
  ar_UC = ar_UC[ , idx_c, , drop=FALSE]
  
  # cumulate the VMA coefficients over lags 'j', from Kilian,Luetkepohl 2017:114, Ch.4.3
  R.vma = aux_var2vma(A=A, B=diag(dim_K), dim_p=dim_p, n.ahead=dim_T-1)
  HD    = array(0, dim=dim(ar_UC), dimnames=dimnames(ar_UC))
  for(j in 0:(dim_T-1)){
    idx_j = (j+1):dim_T  # periods affected by lag 'j'
    idx_l = idx_j - j    # periods of the lagged impulses
    HD[ , , idx_j] = HD[ , , idx_j] + c(R.vma$PHI[ , , j+1] %*% matrix(ar_UC[ , , idx_l], nrow=dim_K))  # K x (C*T_j) matrix
  }
  
  # check the adding-up
  Y = x$y[ , idx_t, drop=FALSE]
  R.error = max(abs(Y - apply(HD, MARGIN=c(1,3), sum)))
  if(R.error > 1e-8 * max(1, abs(Y))){
    warning("The components do not add up to the observed series (max. deviation ",
            signif(R.error, 3), "). Please check the alignment of 'y', 'D', and 'resid'.")
  }
  
  # return result
  dimnames(Y) = list(names_k, NULL)
  result = list(HD=HD, y=Y, shock=shock, time=1:dim_T)
  class(result) = "svarhd"
  return(result)
}



#### S3 methods for objects of class 'svarhd' ####
#' @export
print.svarhd <- function(x, ...){
  # define
  dim_K = dim(x$HD)[1]
  dim_S = nrow(x$shock)
  dim_T = dim(x$HD)[3]
  names_c = dimnames(x$HD)[[2]]
  R.error = max(abs(x$y - apply(x$HD, MARGIN=c(1,3), sum)))  # adding-up of the components
  
  # print
  cat("### Historical decomposition ###\n")
  cat("Variables:  ", dim_K, "\n", sep="")
  cat("Shocks:     ", dim_S, "\n", sep="")
  cat("Periods:    ", dim_T, " (", x$time[1], " to ", x$time[dim_T], ")\n", sep="")
  cat("Components: ", paste(names_c, collapse=", "), "\n", sep="")
  cat("Max. deviation of the summed components from the observed series: ", format(signif(R.error, 3)), "\n", sep="")
  invisible(x)
}


#' @title Plot Historical Decompositions
#' @description Plots the historical decomposition of each variable in a separate facet.
#' @param x Object of class '\code{svarhd}'.
#' @param ... Currently not used.
#' @param selection List of two vectors, which select the variables and the components
#'   to be plotted by their indexes or names, as in \strong{svars}' plot of IRF.
#'   If components are dropped, the stacked effects no longer add up to the observed series.
#'   If \code{NULL} (the default), all variables and components are plotted.
#' @param type Character. Either \code{"lines"} (the default) for a line of each
#'   component, \code{"areas"} for stacked areas, \code{"bars"} for stacked bars
#'   separated by gaps, or \code{"steps"} for stacked bars without gaps between
#'   the periods, i.e. stacked step areas.
#'   The observed series is drawn as a black line in each type. 
#' @param dtr Logical. If \code{TRUE} (the default), the deterministic term
#'   and the initial state are displayed as components. If \code{FALSE}, they are
#'   netted out of the '\code{observed}' series, which is then labeled as '\code{adjusted}'.
#'
#' @return A '\code{ggplot}' object.
#' @seealso \ldots \code{\link{hd.exact}} with example plots.
#'
#' @import ggplot2
#' @importFrom reshape2 melt
#' @importFrom scales hue_pal
#' @method plot svarhd
#' @export
#'
plot.svarhd <- function(x, ..., selection=NULL, type=c("lines", "areas", "bars", "steps"), dtr=TRUE){
  # define
  type = match.arg(type)
  HD   = x$HD
  Y    = x$y
  
  # optionally, net the deterministic and initial components out of the observed series
  idx_dtr = which(dimnames(HD)[[2]] %in% c("deterministic", "initial"))
  if(!dtr && length(idx_dtr) > 0){
    Y  = Y - apply(HD[ , idx_dtr, , drop=FALSE], c(1,3), sum)
    HD = HD[ , -idx_dtr, , drop=FALSE]
  }
  
  # optionally, sub-select variables and components
  idx_k = if( length(selection) < 1 ){ 1:dim(HD)[1] }else{ selection[[1]] }
  idx_c = if( length(selection) < 2 ){ 1:dim(HD)[2] }else{ selection[[2]] }
  HD = HD[idx_k, idx_c, , drop=FALSE]
  Y  =  Y[idx_k, , drop=FALSE]
  
  # names for variables and for components
  names_k = dimnames(HD)[[1]]  # names of selected variables
  names_c = dimnames(HD)[[2]]  # names of selected components
  names_x = c("unidentified", "initial", "deterministic")  # all non-shock components
  names_s = setdiff(dimnames(x$HD)[[2]], names_x)  # all shocks, for colors independent of 'selection'
  names_y = if(dtr){ "observed" }else{ "adjusted" }
  
  # colors: black for the observed series, default hues for the shocks, grays otherwise
  R.colors = c(scales::hue_pal()(length(names_s)), "grey80", "grey60", "grey40", "black")
  names(R.colors) = c(names_s, names_x, names_y)
  
  # long data.frame for the observed series, where factors preserve the order of facets and legend
  names_d = list(variable=names_k, component=names_c, time=x$time)
  df_y = reshape2::melt(array(Y, dim=dim(Y), dimnames=names_d[-2]), value.name="value")
  df_y$variable  = factor(df_y$variable, levels=names_k)
  df_y$component = names_y
  
  # long data.frame for the HD components, where factors preserve the order of facets and legend
  if(type == "areas"){
    ### Insert the interpolated zero-crossings of each component such that no ...
    ### component changes its sign between two periods and the areas leave no white gaps.
    dim_C = length(names_c)  # number of all HD components
    L.df  = list()
    for(k in seq_along(names_k)){
      HD_k   = matrix(HD[k, , ], nrow=dim_C)  # C x T
      HD_k0  = HD_k[ , -ncol(HD_k), drop=FALSE]
      HD_k1  = HD_k[ , -1, drop=FALSE]
      idx_z  = which(HD_k0 * HD_k1 < 0, arr.ind=TRUE)
      t_zero = x$time[idx_z[ , 2]] + diff(x$time)[idx_z[ , 2]] * HD_k0[idx_z] / (HD_k0[idx_z] - HD_k1[idx_z])
      time_k = sort(unique(c(x$time, t_zero)))
      HD_k   = t(apply(HD_k, MARGIN=1, function(v) stats::approx(x$time, v, xout=time_k)$y))
      L.df[[k]] = data.frame(variable=names_k[k], 
                             component=rep(names_c, times=length(time_k)), 
                             time=rep(time_k, each=dim_C), 
                             value=c(HD_k))
    }
    df_hd = do.call(rbind, L.df)
    df_hd$variable  = factor(df_hd$variable,  levels=names_k)
    df_hd$component = factor(df_hd$component, levels=names_c)
  }else{
    df_hd = reshape2::melt(array(HD, dim=dim(HD), dimnames=names_d), value.name="value")
    df_hd$variable  = factor(df_hd$variable,  levels=names_k)
    df_hd$component = factor(df_hd$component, levels=names_c)
  }
  
  # stfu R CMD check vs. ggplot2 (common practice, aes_ is deprecated)
  time = value = component = NULL
  
  # plot the HD
  F.hd = ggplot2::ggplot() +  # base plot
    facet_wrap(~variable, ncol=1, scales="free_y", labeller=label_parsed) +
    labs(x="Time", y=NULL, color=NULL, fill=NULL, linetype=NULL) +
    theme_bw()
  
  if(type == "lines"){
    F.hd = F.hd +
      geom_hline(yintercept=0, color="grey50") +
      geom_line(data=df_hd, aes(x=time, y=value, color=component)) +
      geom_line(data=df_y,  aes(x=time, y=value, color=component)) +  # observed series on top
      scale_color_manual(values=R.colors, breaks=c(names_y, names_c), labels=parse(text=c(names_y, names_c)))
  }else{
    # The default 'position_stack' stacks positive and negative values separately with the ...
    # first component outermost and thus the deterministic term (last component) closest to zero.
    bar_width = min(diff(x$time))  # distance between two periods
    if(type == "areas"){
      F.hd = F.hd + geom_area(data=df_hd, aes(x=time, y=value, fill=component), stat="identity")
    }else if(type == "bars"){
      F.hd = F.hd + geom_bar(data=df_hd, aes(x=time, y=value, fill=component), stat="identity", width=0.9*bar_width)
    }else if(type == "steps"){  # adjacent bars, outlined in their fill color to hide the anti-aliasing seams between them
      F.hd = F.hd + geom_bar(data=df_hd, aes(x=time, y=value, fill=component, color=component), stat="identity", width=bar_width, linewidth=0.2) +
        scale_color_manual(values=R.colors[names_c], guide="none")
    }
    F.hd = F.hd +
      geom_line(data=df_y, aes(x=time, y=value, linetype=component)) +
      scale_fill_manual(values=R.colors[names_c], breaks=names_c, labels=parse(text=names_c)) +
      scale_linetype_manual(values="solid", labels=parse(text=names_y)) +
      guides(linetype=guide_legend(order=1), fill=guide_legend(order=2))
  }
  return(F.hd)
}

