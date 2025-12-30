#include <RcppArmadillo.h> // might cause problem, installing gfortran-6.1.pkg from the R website solves the problem: https://stackoverflow.com/questions/35999874/mac-os-x-r-error-ld-warning-directory-not-found-for-option
using namespace Rcpp;
using namespace arma;
// [[Rcpp::depends(RcppArmadillo)]]

double nloglik_share_bE_c(const arma::vec& par, 
                          const arma::mat& Y, const arma::mat& A, const arma::mat& E,
                          const arma::mat& XY, const arma::mat& ZY, const arma::mat& XA, const arma::mat& XE, 
                          const arma::mat& betaY, const arma::mat& betaA, const arma::mat& betaE,
                          const arma::mat& G, const double& var){
  
  arma::mat  etaE1 = XE*betaE.row(0).t() + par(0);
  arma::mat  etaE2 = XE*betaE.row(1).t() - par(0);
  arma::mat  etaY = XY*betaY + par(1) + ZY*par.rows(2,3);
  arma::mat  etaA = XA*betaA + par(4);

  double target =  - accu(pow(Y-etaY,2) / (2*var)) +
    accu(etaA%A - log(1+exp(etaA))) +
    accu(etaE1 % (E==1) + etaE2 % (E==2) - log(1+exp(etaE1)+exp(etaE2)) ) -
    0.5 * as_scalar(par.t() * inv(G) * par);
  
  return -target;
}

arma::vec ngrd_share_bE_c(const arma::vec& par, 
                          const arma::mat& Y, const arma::mat& A, const arma::mat& E,
                          const arma::mat& XY, const arma::mat& ZY, const arma::mat& XA, const arma::mat& XE, 
                          const arma::mat& betaY, const arma::mat& betaA, const arma::mat& betaE,
                          const arma::mat& G, const double& var){
  
  arma::mat  etaE1 = XE*betaE.row(0).t() + par(0);
  arma::mat  etaE2 = XE*betaE.row(1).t() - par(0);
  arma::mat  Yresid = Y - XY*betaY - par(1) - ZY*par.rows(2,3);
  arma::mat  etaA = XA*betaA + par(4);
  
  arma::mat ZY0; ZY0.ones(ZY.n_rows, 1);
  arma::vec res(5);
  
  arma::mat e2 = exp(etaA), e3 = exp(etaE1), e4 = exp(etaE2);
  res(0) = accu((E==1) - (E==2) - (e3-e4)/(1+e3+e4) ); //bE
  res.rows(1,3) = join_rows(ZY0, ZY).t() * Yresid / var; //bY
  res(4) = accu(A - e2/(1+e2)); //bA
  res = res - inv(G) * par;
  return -res;
  
}

// [[Rcpp::export]]
arma::mat nhess_share_bE_c(const arma::vec& par, 
                           const arma::mat& Y, const arma::mat& A, const arma::mat& E,
                           const arma::mat& XY, const arma::mat& ZY, const arma::mat& XA, const arma::mat& XE, 
                           const arma::mat& betaY, const arma::mat& betaA, const arma::mat& betaE,
                           const arma::mat& G, const double& var){
  arma::mat  etaE1 = XE*betaE.row(0).t() + par(0);
  arma::mat  etaE2 = XE*betaE.row(1).t() - par(0);
  arma::mat  Yresid = Y - XY*betaY - par(1) - ZY*par.rows(2,3);
  arma::mat  etaA = XA*betaA + par(4);
  
  arma::mat ZY0; ZY0.ones(ZY.n_rows, 1);
  arma::mat res(5,5);
  
  //HY
  arma::mat ZY1 = join_rows(ZY0, ZY);

  for(int j = 0; j < ZY.n_rows; j++){
    res.submat(1,1,3,3) += ZY1.row(j).t() * ZY1.row(j);
  }
  res.submat(1,1,3,3) /= var;
  
  arma::mat e2 = exp(etaA), e3 = exp(etaE1), e4 = exp(etaE2);
  arma::mat denom = 1+e3+e4;
  //HE
  res.submat(0,0,0,0) = accu((e3+e4+4*e3%e4)/pow(denom,2));
  //HA
  res.submat(4,4,4,4) = accu(e2/pow(1+e2,2));
  res = res + inv(G) ;
  return res;
}
  
// [[Rcpp::export]]
Rcpp::List condN_c (arma::vec X2, arma::vec mu1,arma::vec mu2, arma::mat S){
  Rcpp::List out(2);
  
  int l1 = mu1.n_rows; 
  arma::mat S11 = S.submat(0, 0, l1-1, l1-1);
  arma::mat S12 = S.submat(0, l1, l1-1, S.n_cols-1);
  arma::mat S21 = S.submat(l1, 0, S.n_cols-1, l1-1);
  arma::mat S22 = S.submat(l1, l1, S.n_cols-1, S.n_cols-1);
  
  arma::vec d2 = X2 - mu2;
  arma::vec mu1_2 = mu1 + S12 * inv(S22) * d2;
  arma::mat S1_2  = S11 - S12 * inv(S22) * S21;
  
  out[0] = mu1_2;
  out[1] = S1_2;
  
  return out;
} 

// [[Rcpp::export]]
Rcpp::List condbA_c(const arma::vec& bA,
                   const arma::mat& Y, const arma::mat& A, const arma::mat& E,
                   const arma::mat& XY, const arma::mat& ZY, const arma::mat& XA, const arma::mat& XE, 
                   const arma::mat& betaY, const arma::mat& betaA, const arma::mat& betaE,
                   const arma::mat& G, const double& var){
  // Extract R's optim function
  Rcpp::Environment stats("package:stats"); 
  Rcpp::Function optim = stats["optim"];
  
  arma::vec init_val= zeros<vec>(5);
  
  // Call the optim function from R in C++ 
  Rcpp::List opt_results = optim(Rcpp::_["par"]    = init_val,
                                 // Make sure this function is not exported!
                                 Rcpp::_["fn"]     = Rcpp::InternalFunction(&nloglik_share_bE_c),
                                 Rcpp::_["gr"]     = Rcpp::InternalFunction(&ngrd_share_bE_c),
                                 Rcpp::_["method"] = "BFGS",
                                 // Pass in the other parameters as everything
                                 // is scoped environmentally
                                 Rcpp::_["Y"] = Y,
                                 Rcpp::_["A"] = A,
                                 Rcpp::_["E"] = E,
                                 Rcpp::_["XY"] = XY,
                                 Rcpp::_["ZY"] = ZY,
                                 Rcpp::_["XA"] = XA,
                                 Rcpp::_["XE"] = XE,
                                 Rcpp::_["betaY"] = betaY,
                                 Rcpp::_["betaA"] = betaA,
                                 Rcpp::_["betaE"] = betaE,
                                 Rcpp::_["G"] = G,
                                 Rcpp::_["var"] = var);
  
  // Extract out the estimated parameter values
  arma::vec out = Rcpp::as<arma::vec>(opt_results[0]);
  
  arma::mat I = nhess_share_bE_c(out,Y,A,E,XY,ZY,XA,XE,
                                 betaY,betaA,betaE,G,var);
    
  
  Rcpp::List res = condN_c(bA, out.rows(0,3), out.rows(4,4), inv(I));
  // Return estimated values
  
  return res;
  
}
  
// [[Rcpp::export]]
void set_seed(double seed) {
  Rcpp::Environment base_env("package:base");
  Rcpp::Function set_seed_r = base_env["set.seed"];
  set_seed_r(std::floor(std::fabs(seed)));
}

// [[Rcpp::export]]
arma::mat mvrnormArma(int n, const arma::vec& mu, const arma::mat& sigma) {
  int q = sigma.n_cols;
  arma::mat Y = arma::randn(q, n); // ncols x n matrix
  // chol.t() * chol = sigma
  return arma::repmat(mu, 1, n) + arma::chol(sigma).t() * Y;
}

// [[Rcpp::export]]
Rcpp::NumericVector ns_c(const Rcpp::NumericVector& x,const Rcpp::NumericVector& kn,const Rcpp::NumericVector& Bkn) {
  Rcpp::Environment base_env("package:splines");
  Rcpp::Function ns = base_env["ns"];
  Rcpp::NumericVector res = ns(x, _["knots"] = kn,_["Boundary.knots"] = Bkn);
  return(res);
}

// [[Rcpp::export]]
arma::mat ns_cc(const Rcpp::NumericVector& x,const Rcpp::NumericVector& kn,const Rcpp::NumericVector& Bkn) {
  Rcpp::Environment base_env("package:splines");
  Rcpp::Function ns = base_env["ns"];
  Rcpp::NumericVector res = ns(x, _["knots"] = kn,_["Boundary.knots"] = Bkn);
  arma::mat res1(res);
  int n = x.length();
  return(reshape(res1,n,kn.length()+1));
}

// [[Rcpp::export]]
arma::uvec rmultinom_1(int size, Rcpp::NumericVector &probs, int N) {
  arma::ivec outcome(N);
  R::rmultinom(size, probs.begin(), N, outcome.begin());
  return find(outcome == 1);
}


// [[Rcpp::export]]
Rcpp::List impute(double seed, int npost, int Tl, int condTl,
                    const arma::vec& bA,
                    const arma::mat& Y, const arma::mat& A, 
                    const arma::mat& XY, const arma::mat& ZY, const arma::mat& XA, const arma::mat& XE, 
                    const arma::mat& betaY, const arma::mat& betaA, const arma::cube& betaE,
                    const arma::cube& G, const arma::vec& var,
                    const Rcpp::NumericVector& ybound, const Rcpp::NumericVector& knots){
  
  //int npost = betaY.n_rows;
  //Rcpp::NumericVector ybound = NumericVector::create(-3.923011, 2.669758);
  Rcpp::NumericVector xvec(1);
  //Rcpp::NumericVector knots = NumericVector::create(-0.004011423);
  Rcpp::NumericVector pE(3);
  
  int nb = 5; //bE0, bY0, bY1, bY2, bA
  int a = A.size();
  arma::mat  Yimp(npost, Tl);
  arma::mat Eimp = zeros(npost, Tl);
  arma::mat  XAj, XEj;
  arma::mat  etaYt,etaE1, etaE2;
  
  double e1, e2, denom;
  
  arma::vec bstar(nb-1);
  Rcpp::List cdbA(2);
  arma::vec bm = zeros(nb);
  arma::mat Gj, betaEj;
  
  set_seed(seed);
  for(int j = 0; j < npost; j ++){
    
    Yimp.submat(j,0,j,condTl-2) = Y.t(); //Y from day 1 to day condTl-1
    Gj = G.subcube(span(j),span(),span()) ;
    XAj = XA; XEj = XE;
    
    for(int t = condTl; t <= Tl; t++){
      Rcpp:: Rcout << "j " << j << " t "<< t  << std::endl ;
      // obtain real-time updated bstar
      if(t==1){
        cdbA = condN_c(bA, bm.rows(0,nb-2), bm.rows(nb-1,nb-1),  Gj );
        
      } else {
        
        cdbA = condbA_c(bA, 
                        Yimp.submat(j,0,j,t-2).t(), 
                        A.submat(0,0,std::min(t-2,a-1),0), 
                        Eimp.submat(j,0,j,t-2).t(), 
                        XY.rows(0,t-2), ZY.rows(0,t-2), 
                        XAj.rows(0,std::min(t-2,a-1)), XEj.rows(0,t-2),
                        betaY.row(j).t(), betaA.row(j).t(), 
                        betaE.subcube(span(j),span(),span()),
                        Gj, var(j));
        
      }
      
      // draw outcomes
      bstar = mvrnormArma(1, cdbA[0], cdbA[1]);
      etaYt = XY.row(t-1)*betaY.row(j).t() + bstar(1) +ZY.row(t-1)*bstar.rows(2,3);
      Yimp(j, t-1) = etaYt(0) + R::rnorm(0,1)*sqrt(var(j));
      
      if(t<Tl){
        xvec(0) = Yimp(j, t-1);
        XEj.submat(t, 18, t, 19) = ns_cc(xvec, knots, ybound );
        
        //XEj(t, 18) = 1;//Yqlag1
        //XEj(t, 19) = 2;//Yqlag2
        XEj(t, 20) = A(t-1,0)*XEj(t,18);//AYqlag1
        XEj(t, 21) = A(t-1,0)*XEj(t,19);//AYqlag2
        
        XAj.submat(t, 17, t, 18) = XEj.submat(t, 18, t, 19);
        //XAj(t, 17) = 1;//Yqlag1
        //XAj(t, 18) = 2;//Yqlag1
      }
      
      betaEj = betaE.subcube(span(j),span(),span());
      etaE1 = XEj.row(t-1)*betaEj.row(0).t() + bstar(0);
      etaE2 = XEj.row(t-1)*betaEj.row(1).t() - bstar(0);
      
      e1 = exp(as_scalar(etaE1));
      e2 = exp(as_scalar(etaE2));
      denom = 1+e1+e2;
      pE(0) = 1/denom; pE(1) = e1/denom; pE(2) = e2/denom;
      Eimp(j,t-1) = rmultinom_1(1,pE,pE.length())(0);
      if(Eimp(j,t-1) > 0){
        break;
      }
        
    }//t
  
    
  }//j
  
  Rcpp::List res(2);
  res[0] = Yimp;
  res[1] = Eimp;
  
  return res;
}

// [[Rcpp::export]]
int rmultinom_e(Rcpp::NumericVector &pE, double r) {
  
  if(r <= pE(0)){
    return 0;
  } else if(r <= pE(0)+pE(1)){
    return 1;
  } else {
    return 2;
  }
}

// [[Rcpp::export]]
arma::mat mvrnormArma_e(const arma::vec& mu, const arma::mat& sigma, const arma::mat& rdY) {
  return mu + arma::chol(sigma).t() * rdY;
}

// [[Rcpp::export]]
Rcpp::List impute_e(int npost, int Tl, int condTl,
                    const arma::vec& bA,
                    const arma::mat& Y, const arma::mat& A, 
                    const arma::mat& XY, const arma::mat& ZY, const arma::mat& XA, const arma::mat& XE, 
                    const arma::mat& betaY, const arma::mat& betaA, const arma::cube& betaE,
                    const arma::cube& G, const arma::vec& var,
                    const Rcpp::NumericVector& ybound, const Rcpp::NumericVector& knots,
                    const arma::mat& rdu, const arma::mat& rdn, const arma::mat& rdmvn){
  // replace seed by pre-specified random numbers for comparable scenarios
  //rdmvn should be of dimension (nb-1) x npost
  //rdu and rdn of dimension npost x Tl
  //int npost = betaY.n_rows;
  
  //Rcpp::NumericVector ybound = NumericVector::create(-3.923011, 2.669758);//obtained from Step6 Merge and Data Processing.R, ns of Y
  Rcpp::NumericVector xvec(1);
  //Rcpp::NumericVector knots = NumericVector::create(-0.004011423);
  Rcpp::NumericVector pE(2);
  
  int nb = 5; //bE0, bY0, bY1, bY2, bA

  arma::mat  Yimp(npost, Tl);
  arma::mat Eimp = zeros(npost, Tl);
  arma::mat  XAj, XEj;
  arma::mat  etaYt,etaE1, etaE2;
  
  double e1, e2, denom;
  
  arma::vec bstar(nb-1);
  Rcpp::List cdbA(2);
  arma::vec bm = zeros(nb);
  arma::mat Gj, betaEj;
  
  int a = 1000;
  for(int k = 1; k <= Tl; k++){
   
    if(A(k-1,0)==1){
      if(k==1){
        a = k;
      } else {
        if(A(k-2,0)==0){
          a = k;
        }
      }
    }
  }
  for(int j = 0; j < npost; j ++){
    
    if( j == floor(j/50)*50)
      Rcpp:: Rcout << "j " << j << std::endl ;
    
    if(condTl >= 2) Yimp.submat(j,0,j,condTl-2) = Y.t(); //Y from day 1 to day condTl-1
  
    Gj = G.subcube(span(j),span(),span()) ;
    XAj = XA; XEj = XE;
    
    for(int t = condTl; t <= Tl; t++){

      // obtain real-time updated bstar
      if(t==1){
        cdbA = condN_c(bA, bm.rows(0,nb-2), bm.rows(nb-1,nb-1), Gj );
      } else {
        
        cdbA = condbA_c(bA, 
                        Yimp.submat(j,0,j,t-2).t(), 
                        A.submat(0,0,std::min(t-2,a-1),0), 
                        Eimp.submat(j,0,j,t-2).t(), 
                        XY.rows(0,t-2), ZY.rows(0,t-2), 
                        XAj.rows(0,std::min(t-2,a-1)), XEj.rows(0,t-2),
                        betaY.row(j).t(), betaA.row(j).t(), 
                        betaE.subcube(span(j),span(),span()),
                        Gj, var(j));
        
      }
      
      // draw outcomes
      bstar = mvrnormArma_e(cdbA[0], cdbA[1], rdmvn.col(j));
      
      etaYt = XY.row(t-1)*betaY.row(j).t() + bstar(1) +ZY.row(t-1)*bstar.rows(2,3);
      Yimp(j, t-1) = etaYt(0) + rdn(j,t-1)*sqrt(var(j));
      
      if(t<Tl){
        xvec(0) = Yimp(j, t-1);
        XEj.submat(t, 18, t, 19) = ns_cc(xvec, knots, ybound );
        
        //XEj(t, 18) = 1;//Yqlag1
        //XEj(t, 19) = 2;//Yqlag2
        XEj(t, 20) = A(t-1,0)*XEj(t,18);//AYqlag1
        XEj(t, 21) = A(t-1,0)*XEj(t,19);//AYqlag2
        
        XAj.submat(t, 17, t, 18) = XEj.submat(t, 18, t, 19);
        //XAj(t, 17) = 1;//Yqlag1
        //XAj(t, 18) = 2;//Yqlag1
      }
      
      betaEj = betaE.subcube(span(j),span(),span());
      etaE1 = XEj.row(t-1)*betaEj.row(0).t() + bstar(0);
      etaE2 = XEj.row(t-1)*betaEj.row(1).t() - bstar(0);
      
      e1 = exp(as_scalar(etaE1));
      e2 = exp(as_scalar(etaE2));
      denom = 1+e1+e2;
      pE(0) = 1/denom; pE(1) = e1/denom; 
      //Eimp(j,t-1) = rmultinom_1(1,pE,pE.length())(0);
      Eimp(j,t-1) = rmultinom_e(pE, rdu(j,t-1));
      if(Eimp(j,t-1) > 0){
        break;
      }
      
    }//t
    
    
  }//j
  
  Rcpp::List res(2);
  res[0] = Yimp;
  res[1] = Eimp;
  
  return res;
}

// [[Rcpp::export]]
Rcpp::List impute_rA(int npost, int Tl, int condTl,
                    const arma::vec& bA,
                    const arma::mat& Y, const arma::mat& A, 
                    const arma::mat& XY, const arma::mat& ZY, const arma::mat& XA, const arma::mat& XE, 
                    const arma::mat& betaY, const arma::mat& betaA, const arma::cube& betaE,
                    const arma::cube& G, const arma::vec& var,
                    const arma::mat& rdu, const arma::mat& rdn, 
                    const arma::mat& rdmvn, const arma::mat& rdu_A){
  // probabilistically impute sequence of treatment
  // replace seed by pre-specified random numbers for comparable scenarios
  //rdmvn should be of dimension (nb-1) x npost
  //rdu and rdn of dimension npost x Tl
  //int npost = betaY.n_rows;
  //a etaA pA Aimp rdu_A XYj ZYj; A is now A_model
  Rcpp::NumericVector ybound = NumericVector::create(-3.923011, 2.669758);//obtained from Step6 Merge and Data Processing.R, ns of Y
  Rcpp::NumericVector xvec(1);
  Rcpp::NumericVector knots = NumericVector::create(-0.004011423);
  Rcpp::NumericVector pE(2);
  //Rcpp::NumericVector cumpE(2);
  
  int nb = 5; //bE0, bY0, bY1, bY2, bA
  int a , ainit; 
  double pA;
  arma::mat  Yimp(npost, Tl);
  arma::mat Eimp = zeros(npost, Tl);
  arma::mat Aimp = zeros(npost, Tl);
  arma::mat  XAj, XEj, XYj, ZYj;
  arma::mat  etaYt, etaA, etaE1, etaE2;
  arma::mat Atime;
  
  double e1, e2, denom;
  
  arma::vec bstar(nb-1);
  Rcpp::List cdbA(2);
  arma::vec bm = zeros(nb);
  arma::mat Gj, betaEj;
  
  //intialize a and Atime for day 1 to day condTl-1
  ainit = 1000;
  Atime = zeros(Tl, 1);
  //given trt up to day condTl-1, can impute Atime to day condTl
  if(condTl >=2 & A(condTl-2,0) == 1){ 
    
    for(int k = 2; k<=condTl; k++){//Atime imputation for day 2~condTl; day 1 Atime always zero b/c earliest init is day 1
      if(A(k-2,0)==1){
        Atime(k-1,0) = Atime(k-2,0)+1;
        if(Atime(k-1,0) == 1) ainit = k-1; // if day k Atime = 1, then trt initiated on day k-1
      } 
    }
  }
  // checkpoint, Atime for day 1 to day condTl should equal that in XE 18th col (index 17)
  for(int k = 0; k < condTl; k++){
    if(Atime(k,0) != XE(k,17))  stop("Atime in XE does not match info from A before day condTl+1.");
  }
  
  for(int j = 0; j < npost; j ++){
    
    if( j == floor(j/100)*100)
      Rcpp:: Rcout << "j " << j << std::endl ;
    
    if(condTl >=2){//if condTl==1, only use baseline to start with, Y and A be NULL
      Yimp.submat(j,0,j,condTl-2) = Y.t(); //Y from day 1 to day condTl-1
      Aimp.submat(j,0,j,condTl-2) = A.t(); //A from day 1 to day condTl-1
    }
    a = ainit;
    
    Gj = G.subcube(span(j),span(),span()) ;
    XAj = XA; XEj = XE; XYj = XY; ZYj = ZY;
    
    
    for(int t = condTl; t <= Tl; t++){
      
      // generate current treatment -- if prev A is 1, current A is 1, otherwise impute
      if((t>=2 & Aimp(j,t-2) == 0) | (t == 1)){
        etaA = XAj.row(t-1)*betaA.row(j).t() + bA;
        pA = exp(etaA(0))/ (1+exp(etaA(0)));
        if(rdu_A(j, t-1) <= pA){ // initiation at day t
          Aimp(j, t-1) = 1;
          a = t;
        } else { // not yet initiated at day t
          Aimp(j, t-1) = 0;
        }
        Atime(t-1, 0) = 0;//prevent overwrite across j's
      } else {
        Aimp(j, t-1) = 1;
        Atime(t-1, 0) = Atime(t-2, 0) + 1;
      }
      
      
      // obtain real-time updated bstar
      if(t==1){
        cdbA = condN_c(bA, bm.rows(0,nb-2), bm.rows(nb-1,nb-1), Gj );
        
      } else {
        
        cdbA = condbA_c(bA, 
                        Yimp.submat(j,0,j,t-2).t(), 
                        Aimp.submat(j,0,j,std::min(t-2,a-1)).t(), 
                        Eimp.submat(j,0,j,t-2).t(), 
                        XYj.rows(0,t-2), ZYj.rows(0,t-2), 
                        XAj.rows(0,std::min(t-2,a-1)), XEj.rows(0,t-2),
                        betaY.row(j).t(), betaA.row(j).t(), 
                        betaE.subcube(span(j),span(),span()),
                        Gj, var(j));
        
      }
      
      // draw outcomes
      bstar = mvrnormArma_e(cdbA[0], cdbA[1], rdmvn.col(j));
      
      etaYt = XYj.row(t-1)*betaY.row(j).t() + bstar(1) +ZYj.row(t-1)*bstar.rows(2,3);
      Yimp(j, t-1) = etaYt(0) + rdn(j,t-1)*sqrt(var(j));
      
      if(t<Tl){
        xvec(0) = Yimp(j, t-1);
        XEj.submat(t, 18, t, 19) = ns_cc(xvec, knots, ybound );
        
        //XEj(t, 18) = 1;//Yqlag1
        //XEj(t, 19) = 2;//Yqlag2
        XEj(t, 20) = Aimp(j, t-1)*XEj(t,18);//AYqlag1
        XEj(t, 21) = Aimp(j, t-1)*XEj(t,19);//AYqlag2
        
        XAj.submat(t, 17, t, 18) = XEj.submat(t, 18, t, 19);
        //XAj(t, 17) = 1;//Yqlag1
        //XAj(t, 18) = 2;//Yqlag1
        
        // update time since trt initiation for XEj, ZYj, and XYj
        if(a <= t){//if trt initiated by day t, then Atime(day t+1) = Atime(day t)+1 
          XEj(t, 17) = Atime(t-1,0)+1;
        } else {
          XEj(t, 17) =0;
        }
        XYj(t, 17) = XEj(t, 17);
        ZYj(t, 1)  = XEj(t, 17);
        
      }
      
      betaEj = betaE.subcube(span(j),span(),span());
      etaE1 = XEj.row(t-1)*betaEj.row(0).t() + bstar(0);
      etaE2 = XEj.row(t-1)*betaEj.row(1).t() - bstar(0);
      
      e1 = exp(as_scalar(etaE1));
      e2 = exp(as_scalar(etaE2));
      denom = 1+e1+e2;
      pE(0) = 1/denom; pE(1) = e1/denom; 
      //Eimp(j,t-1) = rmultinom_1(1,pE,pE.length())(0);
      Eimp(j,t-1) = rmultinom_e(pE, rdu(j,t-1));
      if(Eimp(j,t-1) > 0){
        break;
      }
      
    }//t
    
  }//j
  
  Rcpp::List res(3);
  res[0] = Yimp;
  res[1] = Eimp;
  res[2] = Aimp;
  return res;
}

// [[Rcpp::export]]
Rcpp::List impute_next0(int npost, int Tl, int condTl,
                     const arma::vec& bA,
                     const arma::mat& Y, const arma::mat& A, 
                     const arma::mat& XY, const arma::mat& ZY, const arma::mat& XA, const arma::mat& XE, 
                     const arma::mat& betaY, const arma::mat& betaA, const arma::cube& betaE,
                     const arma::cube& G, const arma::vec& var,
                     const arma::mat& rdu, const arma::mat& rdn, 
                     const arma::mat& rdmvn, const arma::mat& rdu_A){
  // probabilistically impute sequence of treatment
  // replace seed by pre-specified random numbers for comparable scenarios
  //rdmvn should be of dimension (nb-1) x npost
  //rdu and rdn of dimension npost x Tl
  //int npost = betaY.n_rows;
  //a etaA pA Aimp rdu_A XYj ZYj; A is now A_model
  Rcpp::NumericVector ybound = NumericVector::create(-3.923011, 2.669758);//obtained from Step6 Merge and Data Processing.R, ns of Y
  Rcpp::NumericVector xvec(1);
  Rcpp::NumericVector knots = NumericVector::create(-0.004011423);
  Rcpp::NumericVector pE(2);
  //Rcpp::NumericVector cumpE(2);
  
  int nb = 5; //bE0, bY0, bY1, bY2, bA
  int a , ainit; 
  double pA;
  arma::mat  Yimp(npost, Tl);
  arma::mat Eimp = zeros(npost, Tl);
  arma::mat Aimp = zeros(npost, Tl);
  arma::mat  XAj, XEj, XYj, ZYj;
  arma::mat  etaYt, etaA, etaE1, etaE2;
  arma::mat Atime;
  
  double e1, e2, denom;
  
  arma::vec bstar(nb-1);
  Rcpp::List cdbA(2);
  arma::vec bm = zeros(nb);
  arma::mat Gj, betaEj;
  
  //intialize a and Atime for day 1 to day condTl-1
  ainit = 1000;
  Atime = zeros(Tl, 1);
  //given trt up to day condTl-1, can impute Atime to day condTl
  if(condTl >=2 & A(condTl-2,0) == 1){ 
    stop("last observed A should be zero for this function");
  }
  // checkpoint, Atime for day 1 to day condTl should equal that in XE 18th col (index 17)
  for(int k = 0; k < condTl; k++){
    if(Atime(k,0) != XE(k,17))  stop("Atime in XE does not match info from A before day condTl+1.");
  }
  
  for(int j = 0; j < npost; j ++){
    
    if( j == floor(j/100)*100)
      Rcpp:: Rcout << "j " << j << std::endl ;
    
    if(condTl >=2){//if condTl==1, only use baseline to start with, Y and A be NULL
      Yimp.submat(j,0,j,condTl-2) = Y.t(); //Y from day 1 to day condTl-1
      Aimp.submat(j,0,j,condTl-2) = A.t(); //A from day 1 to day condTl-1
    }
    
    a = ainit;
    
    Gj = G.subcube(span(j),span(),span()) ;
    XAj = XA; XEj = XE; XYj = XY; ZYj = ZY;
    
    
    for(int t = condTl; t <= Tl; t++){
      
      if(t==condTl){
        Aimp(j, t-1) = 0;
        Atime(t-1, 0) = 0;
      } else {
        // generate current treatment -- if prev A is 1, current A is 1, otherwise impute
        if(Aimp(j,t-2) == 0){
          etaA = XAj.row(t-1)*betaA.row(j).t() + bA;
          pA = exp(etaA(0))/ (1+exp(etaA(0)));
          if(rdu_A(j, t-1) <= pA){ // initiation at day t
            Aimp(j, t-1) = 1;
            a = t;
          } else { // not yet initiated at day t
            Aimp(j, t-1) = 0;
          }
          Atime(t-1, 0) = 0;//prevent overwrite across j's
        } else {
          Aimp(j, t-1) = 1;
          Atime(t-1, 0) = Atime(t-2, 0) + 1;
        }
      }
      
      
      // obtain real-time updated bstar
      if(t==1){
        cdbA = condN_c(bA, bm.rows(0,nb-2), bm.rows(nb-1,nb-1), Gj );
        
      } else {
        
        cdbA = condbA_c(bA, 
                        Yimp.submat(j,0,j,t-2).t(), 
                        Aimp.submat(j,0,j,std::min(t-2,a-1)).t(), 
                        Eimp.submat(j,0,j,t-2).t(), 
                        XYj.rows(0,t-2), ZYj.rows(0,t-2), 
                        XAj.rows(0,std::min(t-2,a-1)), XEj.rows(0,t-2),
                        betaY.row(j).t(), betaA.row(j).t(), 
                        betaE.subcube(span(j),span(),span()),
                        Gj, var(j));
        
      }
      
      // draw outcomes
      bstar = mvrnormArma_e(cdbA[0], cdbA[1], rdmvn.col(j));
      
      etaYt = XYj.row(t-1)*betaY.row(j).t() + bstar(1) +ZYj.row(t-1)*bstar.rows(2,3);
      Yimp(j, t-1) = etaYt(0) + rdn(j,t-1)*sqrt(var(j));
      
      if(t<Tl){
        xvec(0) = Yimp(j, t-1);
        XEj.submat(t, 18, t, 19) = ns_cc(xvec, knots, ybound );
        
        //XEj(t, 18) = 1;//Yqlag1
        //XEj(t, 19) = 2;//Yqlag2
        XEj(t, 20) = Aimp(j, t-1)*XEj(t,18);//AYqlag1
        XEj(t, 21) = Aimp(j, t-1)*XEj(t,19);//AYqlag2
        
        XAj.submat(t, 17, t, 18) = XEj.submat(t, 18, t, 19);
        //XAj(t, 17) = 1;//Yqlag1
        //XAj(t, 18) = 2;//Yqlag1
        
        // update time since trt initiation for XEj, ZYj, and XYj
        if(a <= t){//if trt initiated by day t, then Atime(day t+1) = Atime(day t)+1 
          XEj(t, 17) = Atime(t-1,0)+1;
        } else {
          XEj(t, 17) =0;
        }
        XYj(t, 17) = XEj(t, 17);
        ZYj(t, 1)  = XEj(t, 17);
        
      }
      
      betaEj = betaE.subcube(span(j),span(),span());
      etaE1 = XEj.row(t-1)*betaEj.row(0).t() + bstar(0);
      etaE2 = XEj.row(t-1)*betaEj.row(1).t() - bstar(0);
      
      e1 = exp(as_scalar(etaE1));
      e2 = exp(as_scalar(etaE2));
      denom = 1+e1+e2;
      pE(0) = 1/denom; pE(1) = e1/denom; 
      //Eimp(j,t-1) = rmultinom_1(1,pE,pE.length())(0);
      Eimp(j,t-1) = rmultinom_e(pE, rdu(j,t-1));
      if(Eimp(j,t-1) > 0){
        break;
      }
      
    }//t
    
  }//j
  
  Rcpp::List res(3);
  res[0] = Yimp;
  res[1] = Eimp;
  res[2] = Aimp;
  return res;
}

// [[Rcpp::export]]
Rcpp::List impute_next1(int npost, int Tl, int condTl,
                        const arma::vec& bA,
                        const arma::mat& Y, const arma::mat& A, 
                        const arma::mat& XY, const arma::mat& ZY, const arma::mat& XA, const arma::mat& XE, 
                        const arma::mat& betaY, const arma::mat& betaA, const arma::cube& betaE,
                        const arma::cube& G, const arma::vec& var,
                        const arma::mat& rdu, const arma::mat& rdn, 
                        const arma::mat& rdmvn){
  // probabilistically impute sequence of treatment
  // replace seed by pre-specified random numbers for comparable scenarios
  //rdmvn should be of dimension (nb-1) x npost
  //rdu and rdn of dimension npost x Tl
  //int npost = betaY.n_rows;
  //a etaA pA Aimp rdu_A XYj ZYj; A is now A_model
  Rcpp::NumericVector ybound = NumericVector::create(-3.923011, 2.669758);//obtained from Step6 Merge and Data Processing.R, ns of Y
  Rcpp::NumericVector xvec(1);
  Rcpp::NumericVector knots = NumericVector::create(-0.004011423);
  Rcpp::NumericVector pE(2);
  //Rcpp::NumericVector cumpE(2);
  
  int nb = 5; //bE0, bY0, bY1, bY2, bA
  int a ; 
  double pA;
  arma::mat  Yimp(npost, Tl);
  arma::mat Eimp = zeros(npost, Tl);
  arma::mat Aimp = zeros(npost, Tl);
  arma::mat  XAj, XEj, XYj, ZYj;
  arma::mat  etaYt, etaE1, etaE2;
  arma::mat Atime;
  
  double e1, e2, denom;
  
  arma::vec bstar(nb-1);
  Rcpp::List cdbA(2);
  arma::vec bm = zeros(nb);
  arma::mat Gj, betaEj;
  
  //intialize a and Atime for day 1 to day condTl-1
  a = condTl;
  Atime = zeros(Tl, 1);
  //given trt up to day condTl-1, can impute Atime to day condTl
  if(condTl >=2 & A(condTl-2,0) == 1){ 
    stop("last observed A should be zero for this function");
  }
  // checkpoint, Atime for day 1 to day condTl should equal that in XE 18th col (index 17)
  for(int k = 0; k < condTl; k++){
    if(Atime(k,0) != XE(k,17))  stop("Atime in XE does not match info from A before day condTl+1.");
  }
  
  for(int j = 0; j < npost; j ++){
    
    if( j == floor(j/100)*100)
      Rcpp:: Rcout << "j " << j << std::endl ;
    
    if(condTl >=2){//if condTl==1, only use baseline to start with, Y and A be NULL
      Yimp.submat(j,0,j,condTl-2) = Y.t(); //Y from day 1 to day condTl-1
    }
    
    //Aimp.submat(j,0,j,condTl-2) = A.t(); //A from day 1 to day condTl-1
    //a = ainit;
    Atime = zeros(Tl, 1);
    
    Gj = G.subcube(span(j),span(),span()) ;
    XAj = XA; XEj = XE; XYj = XY; ZYj = ZY;
    
    
    for(int t = condTl; t <= Tl; t++){
      
      Aimp(j, t-1) = 1;
      
      if((t>=2 & Aimp(j,t-2) == 0) | (t == 1)){
        Atime(t-1, 0) = 0;
      } else {
        Atime(t-1, 0) = Atime(t-2, 0) + 1;
      }
      
      // obtain real-time updated bstar
      if(t==1){
        cdbA = condN_c(bA, bm.rows(0,nb-2), bm.rows(nb-1,nb-1), Gj );
        
      } else {
        
        cdbA = condbA_c(bA, 
                        Yimp.submat(j,0,j,t-2).t(), 
                        Aimp.submat(j,0,j,std::min(t-2,a-1)).t(), 
                        Eimp.submat(j,0,j,t-2).t(), 
                        XYj.rows(0,t-2), ZYj.rows(0,t-2), 
                        XAj.rows(0,std::min(t-2,a-1)), XEj.rows(0,t-2),
                        betaY.row(j).t(), betaA.row(j).t(), 
                        betaE.subcube(span(j),span(),span()),
                        Gj, var(j));
        
      }
      
      // draw outcomes
      bstar = mvrnormArma_e(cdbA[0], cdbA[1], rdmvn.col(j));
      
      etaYt = XYj.row(t-1)*betaY.row(j).t() + bstar(1) +ZYj.row(t-1)*bstar.rows(2,3);
      Yimp(j, t-1) = etaYt(0) + rdn(j,t-1)*sqrt(var(j));
      
      if(t<Tl){
        xvec(0) = Yimp(j, t-1);
        XEj.submat(t, 18, t, 19) = ns_cc(xvec, knots, ybound );
        
        //XEj(t, 18) = 1;//Yqlag1
        //XEj(t, 19) = 2;//Yqlag2
        XEj(t, 20) = Aimp(j, t-1)*XEj(t,18);//AYqlag1
        XEj(t, 21) = Aimp(j, t-1)*XEj(t,19);//AYqlag2
        
        XAj.submat(t, 17, t, 18) = XEj.submat(t, 18, t, 19);
        //XAj(t, 17) = 1;//Yqlag1
        //XAj(t, 18) = 2;//Yqlag1
        
        // update time since trt initiation for XEj, ZYj, and XYj
        if(a <= t){//if trt initiated by day t, then Atime(day t+1) = Atime(day t)+1 
          XEj(t, 17) = Atime(t-1,0)+1;
        } else {
          XEj(t, 17) =0;
        }
        XYj(t, 17) = XEj(t, 17);
        ZYj(t, 1)  = XEj(t, 17);
        
      }
      
      betaEj = betaE.subcube(span(j),span(),span());
      etaE1 = XEj.row(t-1)*betaEj.row(0).t() + bstar(0);
      etaE2 = XEj.row(t-1)*betaEj.row(1).t() - bstar(0);
      
      e1 = exp(as_scalar(etaE1));
      e2 = exp(as_scalar(etaE2));
      denom = 1+e1+e2;
      pE(0) = 1/denom; pE(1) = e1/denom; 
      //Eimp(j,t-1) = rmultinom_1(1,pE,pE.length())(0);
      Eimp(j,t-1) = rmultinom_e(pE, rdu(j,t-1));
      if(Eimp(j,t-1) > 0){
        break;
      }
      
    }//t
    
  }//j
  
  Rcpp::List res(3);
  res[0] = Yimp;
  res[1] = Eimp;
  res[2] = Aimp;
  return res;
}


// [[Rcpp::export]]
Rcpp::List impute_e_bA(int npost, int Tl, int condTl,
                    const arma::vec& bA,
                    const arma::mat& Y, const arma::mat& A, 
                    const arma::mat& XY, const arma::mat& ZY, const arma::mat& XA, const arma::mat& XE, 
                    const arma::mat& betaY, const arma::mat& betaA, const arma::cube& betaE,
                    const arma::cube& G, const arma::vec& var,
                    const Rcpp::NumericVector& ybound, const Rcpp::NumericVector& knots,
                    const arma::mat& rdu, const arma::mat& rdn, const arma::mat& rdmvn){
  // replace seed by pre-specified random numbers for comparable scenarios
  //rdmvn should be of dimension (nb-1) x npost
  //rdu and rdn of dimension npost x Tl
  //int npost = betaY.n_rows;
  
  //Rcpp::NumericVector ybound = NumericVector::create(-3.923011, 2.669758);//obtained from Step6 Merge and Data Processing.R, ns of Y
  Rcpp::NumericVector xvec(1);
  //Rcpp::NumericVector knots = NumericVector::create(-0.004011423);
  Rcpp::NumericVector pE(2);
  
  int nb = 5; //bE0, bY0, bY1, bY2, bA
  
  arma::mat  Yimp(npost, Tl);
  arma::mat Eimp = zeros(npost, Tl);
  arma::mat  XAj, XEj;
  arma::mat  etaYt,etaE1, etaE2;
  
  double e1, e2, denom;
  
  arma::vec bstar(nb-1);
  Rcpp::List cdbA(2);
  arma::vec bm = zeros(nb);
  arma::mat Gj, betaEj;
  
  int a = 1000;
  for(int k = 1; k <= Tl; k++){
    
    if(A(k-1,0)==1){
      if(k==1){
        a = k;
      } else {
        if(A(k-2,0)==0){
          a = k;
        }
      }
    }
  }
  for(int j = 0; j < npost; j ++){
    
    if( j == floor(j/50)*50)
      Rcpp:: Rcout << "j " << j << std::endl ;
    
    if(condTl >= 2) Yimp.submat(j,0,j,condTl-2) = Y.t(); //Y from day 1 to day condTl-1
    
    Gj = G.subcube(span(j),span(),span()) ;
    XAj = XA; XEj = XE;
    
    for(int t = condTl; t <= Tl; t++){
      
      // obtain real-time updated bstar
      if(t==1){
        cdbA = condN_c(bA.rows(j,j), bm.rows(0,nb-2), bm.rows(nb-1,nb-1), Gj );
      } else {
        
        cdbA = condbA_c(bA.rows(j,j), 
                        Yimp.submat(j,0,j,t-2).t(), 
                        A.submat(0,0,std::min(t-2,a-1),0), 
                        Eimp.submat(j,0,j,t-2).t(), 
                        XY.rows(0,t-2), ZY.rows(0,t-2), 
                        XAj.rows(0,std::min(t-2,a-1)), XEj.rows(0,t-2),
                        betaY.row(j).t(), betaA.row(j).t(), 
                        betaE.subcube(span(j),span(),span()),
                        Gj, var(j));
        
      }
      
      // draw outcomes
      bstar = mvrnormArma_e(cdbA[0], cdbA[1], rdmvn.col(j));
      
      etaYt = XY.row(t-1)*betaY.row(j).t() + bstar(1) +ZY.row(t-1)*bstar.rows(2,3);
      Yimp(j, t-1) = etaYt(0) + rdn(j,t-1)*sqrt(var(j));
      
      if(t<Tl){
        xvec(0) = Yimp(j, t-1);
        XEj.submat(t, 18, t, 19) = ns_cc(xvec, knots, ybound );
        
        //XEj(t, 18) = 1;//Yqlag1
        //XEj(t, 19) = 2;//Yqlag2
        XEj(t, 20) = A(t-1,0)*XEj(t,18);//AYqlag1
        XEj(t, 21) = A(t-1,0)*XEj(t,19);//AYqlag2
        
        XAj.submat(t, 17, t, 18) = XEj.submat(t, 18, t, 19);
        //XAj(t, 17) = 1;//Yqlag1
        //XAj(t, 18) = 2;//Yqlag1
      }
      
      betaEj = betaE.subcube(span(j),span(),span());
      etaE1 = XEj.row(t-1)*betaEj.row(0).t() + bstar(0);
      etaE2 = XEj.row(t-1)*betaEj.row(1).t() - bstar(0);
      
      e1 = exp(as_scalar(etaE1));
      e2 = exp(as_scalar(etaE2));
      denom = 1+e1+e2;
      pE(0) = 1/denom; pE(1) = e1/denom; 
      //Eimp(j,t-1) = rmultinom_1(1,pE,pE.length())(0);
      Eimp(j,t-1) = rmultinom_e(pE, rdu(j,t-1));
      if(Eimp(j,t-1) > 0){
        break;
      }
      
    }//t
    
    
  }//j
  
  Rcpp::List res(2);
  res[0] = Yimp;
  res[1] = Eimp;
  
  return res;
}