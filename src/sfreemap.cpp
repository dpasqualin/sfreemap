#include <cmath>
#include <RcppArmadillo.h>
#ifdef _OPENMP
  #include <omp.h>
#else
  #define omp_set_num_threads(x) do {} while(0)
#endif

// [[Rcpp::plugins(openmp)]]

using namespace Rcpp;

// Currently Rcpp have no conversion to cube, so we need this function
arma::cube array_to_cube(NumericVector v, int x, int y, int z) {
    arma::cube cube_array(v.begin(), x, y, z, false);
    return cube_array;
}

// exp(A), where A has no negative values outside of the diagonal, which is always
// true for rate matrices.
//
// Adding a constant c to the diagonal makes all the values positive or zero, and
// exp(A) = exp(-c) * exp(A + cI). The Taylor series then only adds positive
// numbers, so even the smallest probabilities are accurate. To converge fast the
// matrix is divided by 2^k and the result squared k times.
//
// This doesn't use the eigen decomposition of the rate matrix, as it might have
// complex numbers, or not even exist, when the matrix is not symmetric.
arma::mat exp_rates(arma::mat A) {

    double c = -A.diag().min();
    A.diag() += c;

    double norm = arma::accu(A);
    if (!std::isfinite(norm)) {
        A.fill(arma::datum::nan);
        return A;
    }

    int k = norm > 1 ? std::ceil(std::log2(norm)) : 0;
    double scale = std::ldexp(1.0, -k);
    A *= scale;

    // the norm is at most 1, so what is left out is smaller than 1/19! ~ 1e-17
    arma::mat term(A.n_rows, A.n_rows, arma::fill::eye);
    arma::mat ret = term;
    for (int i=1; i<=18; i++) {
        term = term * A / i;
        ret += term;
    }
    ret *= std::exp(-c * scale);

    for (int i=0; i<k; i++) {
        ret = ret * ret;
    }

    return ret;
}

// P(t) = exp(Q*t), the transition probabilities for each edge length t.
// [[Rcpp::depends("RcppArmadillo")]]
// [[Rcpp::export]]
arma::cube transition_probabilities(arma::mat Q, arma::vec edges, int omp) {

    int n_edges = edges.n_elem;
    arma::cube P(Q.n_rows, Q.n_rows, n_edges);

    omp_set_num_threads(omp);
    #pragma omp parallel for default(shared)
    for (int e=0; e<n_edges; e++) {
        P.slice(e) = exp_rates(Q * edges(e));
    }

    return P;
}

// For each edge, returns a matrix M so that
//   M(i,i) is the expected time spent in state i
//   M(i,j) * Q(i,j) is the expected number of transitions from i to j
// given the states at the tips.
//
// If W(a,b) is the likelihood of the data outside of an edge of length t that
// starts in state a and ends in state b, then
//   M(i,j) = integral from 0 to t of sum_ab P(s)(a,i) W(a,b) P(t-s)(j,b) ds / L
// which is the upper right block of t * exp([Q't W; 0 Q't]) / L (Van Loan, 1978).
// [[Rcpp::depends("RcppArmadillo")]]
// [[Rcpp::export]]
arma::cube posterior_moments(arma::mat Q, List tree, List fl, int omp) {

    arma::mat edge = tree["edge"];
    arma::vec edge_length = tree["edge.length"];
    arma::mat f = fl["F"];
    arma::mat g = fl["G"];
    arma::mat s = fl["S"];
    double likelihood = fl["L"];

    int n_edges = edge.n_rows;
    int n = Q.n_rows;
    arma::cube M(n, n, n_edges);

    omp_set_num_threads(omp);
    #pragma omp parallel for default(shared)
    for (int e=0; e<n_edges; e++) {
        int parent = edge(e,0) - 1; // nodes start at 1 in R...
        int child = edge(e,1) - 1;
        // edges are in pruningwise order, so siblings are next to each other
        int sibling = edge(e%2==0 ? e+1 : e-1, 1) - 1;

        arma::mat W = (g.row(parent) % s.row(sibling)).t() * f.row(child);
        // the likelihoods can be really small, so use values up to 1 and scale back
        double scale = W.max();

        arma::mat block(2*n, 2*n, arma::fill::zeros);
        block.submat(0, 0, n-1, n-1) = Q.t() * edge_length(e);
        block.submat(n, n, 2*n-1, 2*n-1) = Q.t() * edge_length(e);
        block.submat(0, n, n-1, 2*n-1) = W / scale;
        block = exp_rates(block);

        M.slice(e) = block.submat(0, n, n-1, 2*n-1) * (edge_length(e) * scale / likelihood);
    }

    return M;
}

// [[Rcpp::depends("RcppArmadillo")]]
// [[Rcpp::export]]
List fractional_likelihoods(List tree, List tree_extra, arma::rowvec prior
                            , NumericVector trans_prob)
{

    int n_edges = tree_extra["n_edges"];
    int n_states = tree_extra["n_states"];
    int n_nodes = tree_extra["n_nodes"];
    int n_tips = tree_extra["n_tips"];
    arma::cube tp = array_to_cube(trans_prob, n_states, n_states, n_edges);

    arma::mat edge = tree["edge"];
    arma::mat states = tree_extra["states"];
    arma::mat f(n_nodes, n_states, arma::fill::zeros);
    arma::mat g(n_nodes, n_states, arma::fill::zeros);
    arma::mat s(n_nodes, n_states, arma::fill::zeros);
    arma::mat t_right(n_states, n_states);
    arma::mat t_left(n_states, n_states);
    double likelihood;
    int i, j, e, p, right, left, root_node;
    List ret;

    // Initialize f
    for (i=0; i<n_tips; i++) {
        f.row(i) = states.row(i);
    }

    // Calculate F_u and S_b
    for (e=0; e<n_edges; e+=2) {
        p = edge(e,0) - 1; // nodes start at 1 in R...
        right = edge(e,1) - 1;
        left = edge(e+1,1) - 1;

        t_right = tp.slice(e);
        t_left = tp.slice(e+1);

        for (i=0; i<n_states; i++) {
            for (j=0; j<n_states; j++) {
                s(right,i) += f(right,j) * t_right(i,j);
                s(left,i)  += f(left,j) * t_left(i,j);
            }
            f(p,i) = s(right,i) * s(left,i);
        }
    }

    // Calculate likelihood using prior and F_root
    root_node = edge(n_edges-1,0)-1;
    likelihood = sum(f.row(root_node) % prior);
    g.row(root_node) = prior;

    // Calculate G_u. Here we go from the parent state j to the child state i, so
    // the probability is P(j,i)
    for (e=n_edges-1; e>=1; e-=2) {
        p = edge(e,0) - 1;
        left = edge(e,1) - 1;
        right = edge(e-1,1) - 1;

        t_left = tp.slice(e);
        t_right = tp.slice(e-1);

        for (i=0; i<n_states; i++) {
            for (j=0; j<n_states; j++) {
                g(left,i)  += g(p,j) * s(right,j) * t_left(j,i);
                g(right,i) += g(p,j) * s(left,j) * t_right(j,i);
            }
        }
    }

    ret["F"] = f;
    ret["G"] = g;
    ret["S"] = s;
    ret["L"] = likelihood;

    return(ret);
}
