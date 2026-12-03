// [[Rcpp::plugins("cpp11")]]
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <vector>
#include <cmath>

using namespace Rcpp;
using namespace arma;

//' rowmeans cpp function
//'
//' @param X a matrix
//' @export
// [[Rcpp::export]]
arma::vec arma_rowMeans(const arma::mat X){
  int       nRows = X.n_rows;
  arma::vec out(nRows);
  for(int i = 0; i < nRows; i++){
    out(i) = mean(X.row(i));
  }

  return(out);
}

//' colmeans cpp function
//'
//' @param X a matrix.
//' @export
// [[Rcpp::export]]
arma::vec arma_colMeans(const arma::mat X){
  int       nCols = X.n_cols;
  arma::vec out(nCols);
  for(int i = 0; i < nCols; i++){
    out(i) = mean(X.col(i));
  }
  return(out);
}

//' calculate the Mn statistic from Cai et al. (2013)
//'
//' @param X samples by covariates (genes)
//' @param Y samples by covariates (genes)
//' @param alpha significance level
//' @export
// [[Rcpp::export]]
List testCov_cpp(arma::mat X, arma::mat Y, double alpha = 0.05){
  int p = X.n_cols, n1 = X.n_rows, n2 = Y.n_rows;
  // tmp and scalev
  double pi     = 3.1415926,
    //qalpha = -log(8*pi) - 2*log(log(1/(1-alpha))),
    //cri    = 4*log(p) - log(log(p)) + qalpha,
    //atmp, btmp,
    CLX, CLX_rev, CLX_p;
  arma::mat Sx, Sy, xa(n1, p), ya(n2, p), Vx, Vy ; //, vx1, vx2, vx3, numo, deno, Tnm, ts1, ts2, ts1_, ts2_;
  arma::vec Xcolm, Ycolm; //, g1(n1), g2(n2), ts(J, fill::zeros);

  Sx = cov(X)*(n1-1)/n1;
  Sy = cov(Y)*(n2-1)/n2;
  Xcolm = arma_colMeans(X);
  Ycolm = arma_colMeans(Y);
  for (int i=0; i < n1; i++){
    xa.row(i) = X.row(i) - Xcolm.t();
  }
  for (int i=0; i < n2; i++){
    ya.row(i) = Y.row(i) - Ycolm.t();
  }

  Vx = (pow(xa.t(),2) * pow(xa,2) / n1) - ((xa.t() * xa) % Sx * 2/n1) + pow(Sx,2);
  Vy = (pow(ya.t(),2) * pow(ya,2) / n2) - ((ya.t() * ya) % Sy * 2/n2) + pow(Sy,2);

  CLX = (pow((Sx - Sy),2) / (Vx/n1 + Vy/n2)).max();
  CLX_rev = CLX - (4*log(p) - log(log(p)));
  CLX_p = 1 - exp(-exp(-CLX_rev/2) / (sqrt(8*pi)));

  return List::create(
    _["pvalue"] = CLX_p,
    _["CLX"] = CLX,
    _["CLX_type1"] = CLX_rev
  );
}

//' Permutation to learn data-specific Gumbel distribution parameters
//'
//' @param X: samples by covariates (genes)
//' @param searchx: candidate change point locations that will be tested.
//' @param start: the start location of the current segment
//' @param nperm: number of permutations
//' @export
// [[Rcpp::export]]
arma::mat CLXstatPerm(arma::mat X, arma::vec searchx, int start, unsigned int nperm){ //
  arma::mat Xperm = X;
  arma::mat X1, X2, statmat(nperm*searchx.size(), 3, fill::zeros);
  List stat_perm;
  arma::uvec permv;
  int t1;
  // X should be cells by genes
  // first permute the matrix
  for(unsigned int j=0; j < nperm; j++){
    permv = randperm(X.n_rows);
    Xperm = X.rows(permv);
    for (unsigned int i =0; i < searchx.size(); i++){
      t1 = searchx(i) - 1;
      X1 = Xperm.rows(0 , t1 - start + 1);
      X2 = Xperm.rows(t1 - start + 2 , X.n_rows - 1);
      stat_perm = testCov_cpp(X1, X2);
      statmat(i + j*searchx.size(),0) = stat_perm[1]; // return the CLX
      statmat(i + j*searchx.size(),1) = t1+1;
      statmat(i + j*searchx.size(),2) = j;
    }
  }

  // return List::create(
  //   _["permv"] = permv,
  //   _["xperm"] = Xperm,
  //   _["t1"] = t1,
  //   _["X1"] = X1,
  //   _["X2"] = X2,
  //   _["statperm"] = stat_perm,
  //   _["statmat"] = statmat
  // );
  return statmat;
}


// [[Rcpp::export]]
arma::uvec calc_ranks(const arma::vec& da_ta) {
  return (arma::sort_index(arma::sort_index(da_ta)) + 1);
}  // end calc_ranks


//' Hierarchical Permutation to learn data-specific Gumbel distribution parameters
//'
//' @param X: samples by covariates (genes)
//' @param searchx: candidate change point locations that will be tested.
//' @param start: the start location of the current segment
//' @param nperm: number of permutations
//' @param nt2: number of varied segment 2. Default is 4, which means we fix the length of segment 1 and vary the length of segment 2 for 4 times. The lengths for the varied segment 2s are equally spaced.
//' @param minband: minimum bandwidth of a segment. Default is 20.
//' @export
// [[Rcpp::export]]
arma::mat CLXPermHier(arma::mat X, arma::vec searchx, int start,unsigned int nt2 = 4, int minband = 20, unsigned int nperm = 100){
  arma::mat Xperm = X;
  arma::mat X1, X2, statmat(nperm*searchx.size()*(nt2+1), 4, fill::zeros);
  List stat_perm;
  arma::uvec permv;
  unsigned int t1, t2;
  // X should be cells by genes
  // first permute the matrix
  for(unsigned int j=0; j < nperm; j++){
    permv = randperm(X.n_rows);
    Xperm = X.rows(permv);
    for (unsigned int i =0; i < searchx.size(); i++){
      t1 = searchx(i) - 1;
      for(unsigned int s=0; s < nt2 + 1; s++){
        t2 = t1 + minband + std::max((int) round((X.n_rows + start - t1 - minband )/nt2), 2) * s;
        if(t2 > X.n_rows-1){
          t2 = X.n_rows-1;
        };
        X1 = Xperm.rows(0 , t1 - start + 1);
        X2 = Xperm.rows(t1 - start + 2 , t2 - start + 1);
        stat_perm = testCov_cpp(X1, X2);
        statmat(s + i*(nt2+1) + j*searchx.size()*(nt2+1),0) = stat_perm[1]; // return the CLX statistic
        statmat(s + i*(nt2+1) + j*searchx.size()*(nt2+1),1) = t1+1;
        statmat(s + i*(nt2+1) + j*searchx.size()*(nt2+1),2) = j;
        statmat(s + i*(nt2+1) + j*searchx.size()*(nt2+1),3) = t2 + 1;
        // std::cout << j << i << s <<"\t"<< t2<< std::endl;
      } // end s
    } // end i
  } // end j

  // return List::create(
  //   _["permv"] = permv,
  //   _["xperm"] = Xperm,
  //   _["t1"] = t1,
  //   _["X1"] = X1,
  //   _["X2"] = X2,
  //   _["statperm"] = stat_perm,
  //   _["statmat"] = statmat
  // );
  return statmat;
}

// [[Rcpp::export]]
double myQnorm(double mp){
  double out = R::qnorm5(mp, 0.0, 1.0, 1, 0);
  return out;
}

// Nonparanormal transform of each column (gene): dense ranks of the integer-truncated values, r/(N+1), qnorm, divided
// by the column's sd. Same output as the first version of this function, computed faster: values are sorted once as
// (value, row) pairs and qnorm(r/(N+1)) is computed once per rank and reused for every gene.
// [[Rcpp::export]]
arma::mat getMatNPN(arma::mat input, int N)
{
  std::vector<double> qcache(N + 2, 0.0);
  std::vector<char> qhave(N + 2, 0);
  std::vector<std::pair<int, int> > kv(N);   // (integer-truncated value, row)
  arma::vec res(N);
  for (int icol = 0; icol < (int)input.n_cols; icol++){
    if (input.col(icol).has_nan()) { arma::vec tmp = sort(input.col(icol)); }   // NaN: same error as before (sort() rejects NaN)
    const double* x = input.colptr(icol);
    for (int i = 0; i < N; i++) { int key = x[i]; kv[i] = std::make_pair(key, i); }
    std::sort(kv.begin(), kv.end());
    int r = 0;
    for (int k = 0; k < N; k++){
      if (k == 0 || kv[k].first != kv[k - 1].first) r++;            // dense rank of the truncated value
      if (!qhave[r]) { double rr = r; qcache[r] = myQnorm(rr / (N + 1)); qhave[r] = 1; }
      res[kv[k].second] = qcache[r];
    }
    double msd = stddev(res);
    for (int i = 0; i < N; i++){
      res[i] = res[i] / msd;
    }
    input.col(icol) = res;
  }
  return input;
}

// =====================================================================
// Revised covcpd (internal functions, called from R/covcpd_search.R).
//  - The same transform (getMatNPN) is applied to every segment, both in the search and in every permuted segment.
//  - A gene whose integer-truncated values are all equal within a segment carries no covariance information there:
//    every gene pair involving it is left out of the maximum. So is a pair whose variance estimate V is ~0 in a
//    segment (inputs are standardized, so V is O(1) for an informative pair; 1e-8 separates rounding from information).
//  - Permutations are drawn up front (drawPerms), so they can be evaluated in blocks on several cores with the same
//    result as on one core.
// =====================================================================

// per-sample pieces (S, V) of the Cai-Liu-Xia statistic, with the same Armadillo expressions as testCov_cpp
static void clx_parts(const arma::mat& X, arma::mat& S, arma::mat& V){
  int p = X.n_cols, n = X.n_rows;
  arma::mat xa(n, p);
  arma::vec cm;
  cm = arma_colMeans(X);
  for (int i=0; i < n; i++){
    xa.row(i) = X.row(i) - cm.t();
  }
  // cov(X) == (xa.t()*xa) / (n-1); the product is formed once and reused for V
  const arma::mat G = xa.t() * xa;
  const arma::mat C = G / double(n-1);
  S = C*(n-1)/n;
  const arma::mat B  = pow(xa,2);
  const arma::mat Bt = B.t();
  V = (Bt * B / n) - (G % S * 2/n) + pow(S,2);
}

// [[Rcpp::export]]
List clxParts(arma::mat X){
  arma::mat S, V;
  clx_parts(X, S, V);
  return List::create(_["S"] = S, _["V"] = V, _["n"] = (int) X.n_rows);
}

// n x nperm matrix of 0-based row permutations
// [[Rcpp::export]]
arma::umat drawPerms(unsigned int n, unsigned int nperm){
  arma::umat P(n, nperm);
  arma::uvec permv;
  for(unsigned int j=0; j < nperm; j++){
    permv = randperm(n);
    P.col(j) = permv;
  }
  return P;
}

// 1 for a column whose integer-truncated values are all equal, else 0
static arma::uvec npn_degenerate(const arma::mat& input){
  arma::uvec d(input.n_cols, fill::zeros);
  for (unsigned int c = 0; c < input.n_cols; c++){
    int v0 = (int) input(0, c); bool same = true;
    for (unsigned int i = 1; i < input.n_rows && same; i++) same = ((int) input(i, c) == v0);
    d(c) = same ? 1u : 0u;
  }
  return d;
}

// transform; degenerate columns are returned as 0 (their pairs are skipped, so the value is unused)
static arma::mat npn1s_transform(const arma::mat& input, arma::uvec& deg){
  deg = npn_degenerate(input);
  arma::mat Z = getMatNPN(input, (int) input.n_rows);
  for (unsigned int c = 0; c < Z.n_cols; c++) if (deg(c) || !Z.col(c).is_finite()) { Z.col(c).zeros(); deg(c) = 1u; }
  return Z;
}

// The exponent of the squared difference below is read at run time, so the square is always computed by pow(), as in the
// build that produced the published results. With a constant 2 the compiler may inline x*x instead, which can differ
// from pow(x, 2) in the last bit.
static volatile double clx_pow2 = 2.0;

// maximum over gene pairs, leaving out pairs with a degenerate gene in either segment and pairs with V < 1e-8 in either
// segment (e.g. a gene that truncates to two values split exactly in half: x^2 is then constant and V is 0)
static double clx_max_skip(const arma::mat& Sx, const arma::mat& Vx, int n1, const arma::mat& Sy, const arma::mat& Vy, int n2,
                           const arma::uvec& dx, const arma::uvec& dy){
  const double two = clx_pow2;
  arma::mat M = pow((Sx - Sy), two) / (Vx/n1 + Vy/n2);
  M.elem(arma::find(Vx < 1e-8 || Vy < 1e-8)).zeros();
  for (unsigned int c = 0; c < M.n_cols; c++) if (dx(c) || dy(c)) { M.col(c).zeros(); M.row(c).zeros(); }
  M.elem(arma::find_nonfinite(M)).zeros();
  return M.max();
}

// [[Rcpp::export]]
arma::uvec npnDegenerate(arma::mat input){ return npn_degenerate(input); }

// [[Rcpp::export]]
arma::mat getMatNPN1S(arma::mat input){ arma::uvec d; return npn1s_transform(input, d); }

// search statistic: segment 1 pieces (from the transformed segment) and its degenerate mask; segment 2 untransformed
// [[Rcpp::export]]
List testCov_skip(arma::mat Sx, arma::mat Vx, int n1, arma::uvec dx, arma::mat Yraw){
  arma::uvec dy; arma::mat Y = npn1s_transform(Yraw, dy); arma::mat Sy, Vy; clx_parts(Y, Sy, Vy);
  return List::create(_["CLX"] = clx_max_skip(Sx, Vx, n1, Sy, Vy, (int) Y.n_rows, dx, dy), _["pvalue"] = NA_REAL);
}

// permutation statistics on the calibration grid: for each permutation j and split t1 in searchx, segment 1 = rows
// 1..t1 of the permuted matrix and segment 2 = the next rows up to nt2 + 1 equally spaced end points
// columns: statistic, t1, permutation index, end point
// [[Rcpp::export]]
arma::mat CLXPermHierNPN1S(arma::mat X, arma::vec searchx, int start, unsigned int nt2, int minband,
                           arma::umat perms, arma::uvec permindex){
  unsigned int nperm = perms.n_cols;
  arma::mat Xperm, X1, X2, S1, V1, S2, V2; arma::uvec d1, d2;
  arma::mat statmat(nperm*searchx.size()*(nt2+1), 4, fill::zeros);
  unsigned int t1, t2; int n1;
  for(unsigned int j=0; j < nperm; j++){
    Xperm = X.rows(perms.col(j));
    for (unsigned int i =0; i < searchx.size(); i++){
      t1 = searchx(i) - 1;
      X1 = npn1s_transform(Xperm.rows(0 , t1 - start + 1), d1); clx_parts(X1, S1, V1); n1 = X1.n_rows;
      for(unsigned int s=0; s < nt2 + 1; s++){
        t2 = t1 + minband + std::max((int) round((X.n_rows + start - t1 - minband )/nt2), 2) * s;
        if(t2 > X.n_rows-1){ t2 = X.n_rows-1; };
        const unsigned int r = s + i*(nt2+1) + j*searchx.size()*(nt2+1);
        X2 = npn1s_transform(Xperm.rows(t1 - start + 2 , t2 - start + 1), d2); clx_parts(X2, S2, V2);
        statmat(r,0) = clx_max_skip(S1, V1, n1, S2, V2, (int) X2.n_rows, d1, d2);
        statmat(r,1) = t1+1; statmat(r,2) = permindex(j); statmat(r,3) = t2 + 1;
      }
    }
  }
  return statmat;
}
