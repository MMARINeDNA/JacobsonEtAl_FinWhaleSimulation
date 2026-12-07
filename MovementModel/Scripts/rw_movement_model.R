
rw_movement_model <- function(xold,sig.w){
  # single stage transition of the model
  # basic 2D random walk
  # inputs: 
  # xold - state at time t-1, column vector
  # outputs:
  # xnew - state at time t, column vector
  
  PHI=matrix(c(1, 0, 0, 1),ncol=2,byrow=F);
  w=matrix(c(sig.w*rnorm(1), sig.w*rnorm(1)));
  
  # apply model: 2D RW
  xnew=PHI%*%t(xold)+w;
  return(t(xnew))
} # end rw_movement_model