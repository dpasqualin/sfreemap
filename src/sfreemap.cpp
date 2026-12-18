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

// C = A * B, for square matrices. They are so small here, usually up to 10x10, that
// calling BLAS takes longer than the calculation.
void multiply(const arma::mat& A, const arma::mat& B, arma::mat& C) {
    const int n = A.n_rows;
    C.zeros();
    for (int j=0; j<n; j++) {
        double* c = C.colptr(j);
        for (int k=0; k<n; k++) {
            const double* a = A.colptr(k);
            const double b = B.at(k,j);
            for (int i=0; i<n; i++) {
                c[i] += a[i] * b;
            }
        }
    }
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
    arma::mat product(A.n_rows, A.n_rows);
    // Armadillo has its own code for matrices up to 4x4, faster than multiply(), but
    // it uses BLAS for the others
    bool tiny = A.n_rows <= 4;
    for (int i=1; i<=18; i++) {
        if (tiny) {
            term = term * A / i;
        } else {
            multiply(term, A, product);
            term = product / i;
        }
        ret += term;
    }
    ret *= std::exp(-c * scale);

    for (int i=0; i<k; i++) {
        if (tiny) {
            ret = ret * ret;
        } else {
            multiply(ret, ret, product);
            ret.swap(product);
        }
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

// Log-likelihood of the states at the tips given the rate matrix Q.
//   edge, edge_length   branches of the tree, where children come before their
//                       parents and siblings are next to each other
//   states              one row for each tip and one column for each state
//   prior               weight of each state at the root, or empty to ignore it
// [[Rcpp::depends("RcppArmadillo")]]
// [[Rcpp::export]]
double log_likelihood(arma::mat Q, const arma::imat& edge, const arma::vec& edge_length
                      , const arma::mat& states, int n_nodes, const arma::vec& prior
                      , int omp)
{
    int n = Q.n_rows;
    int n_edges = edge.n_rows;
    int n_tips = states.n_rows;
    arma::cube tp = transition_probabilities(Q, edge_length, omp);

    // one column for each node, so the states of a node are together in memory
    arma::mat liks(n, n_nodes, arma::fill::zeros);
    liks.head_cols(n_tips) = states.t();

    std::vector<double> x(n), y(n);
    // log-likelihood added by each node
    std::vector<double> node_logL(n_nodes, 0.0);

    for (int first=0, last; first<n_edges; first=last) {
        int node = edge(first,0) - 1; // nodes start at 1 in R...
        last = first;
        while (last < n_edges && edge(last,0) == edge(first,0)) {
            last++;
        }

        std::fill(x.begin(), x.end(), 1.0);
        for (int e=first; e<last; e++) {
            const double* P = tp.slice_memptr(e);
            const double* child = liks.colptr(edge(e,1) - 1);

            std::fill(y.begin(), y.end(), 0.0);
            for (int j=0; j<n; j++) {
                for (int i=0; i<n; i++) {
                    y[i] += P[i + j*n] * child[j];
                }
            }
            for (int i=0; i<n; i++) {
                x[i] *= y[i];
            }

            // from time to time, so it never gets too close to zero. Only once
            // for nodes with two children
            if ((e - first) % 2 == 1 || e == last-1) {
                // long double is what sum() uses in R
                long double sum = 0;
                for (int i=0; i<n; i++) {
                    sum += x[i];
                }
                double total = sum;
                for (int i=0; i<n; i++) {
                    x[i] /= total;
                }
                node_logL[node] += std::log(total);
            }
        }
        std::copy(x.begin(), x.end(), liks.colptr(node));
    }

    if (prior.n_elem > 0) {
        long double sum = 0;
        for (int i=0; i<n; i++) {
            sum += liks(i,n_tips) * prior(i);
        }
        node_logL[n_tips] += std::log((double) sum);
    }

    long double logL = 0;
    for (int node=n_tips; node<n_nodes; node++) {
        logL += node_logL[node];
    }
    return logL;
}

// Only the proportions between the likelihoods of each state matter. Dividing them
// by the largest one avoids numbers that are too small to be represented, which
// otherwise happens on trees with many tips.
arma::rowvec rescale_likelihoods(arma::rowvec x) {
    double max = x.max();
    if (max > 0) {
        x /= max;
    }
    return x;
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
//
// L is the likelihood of the tree. The time spent in all states has to be t, so L
// is also the trace of that block, whatever the scale of W.
// [[Rcpp::depends("RcppArmadillo")]]
// [[Rcpp::export]]
arma::cube posterior_moments(arma::mat Q, List tree, List fl, int omp) {

    arma::vec edge_length = tree["edge.length"];
    arma::mat above = fl["above"];
    arma::mat below = fl["below"];

    int n_edges = edge_length.n_elem;
    int n = Q.n_rows;
    arma::cube M(n, n, n_edges);

    omp_set_num_threads(omp);
    #pragma omp parallel for default(shared)
    for (int e=0; e<n_edges; e++) {
        arma::mat W = above.row(e).t() * below.row(e);

        arma::mat block(2*n, 2*n, arma::fill::zeros);
        block.submat(0, 0, n-1, n-1) = Q.t() * edge_length(e);
        block.submat(n, n, 2*n-1, 2*n-1) = Q.t() * edge_length(e);
        block.submat(0, n, n-1, 2*n-1) = W / W.max();
        block = exp_rates(block);

        arma::mat moments = block.submat(0, n, n-1, 2*n-1);
        M.slice(e) = moments * (edge_length(e) / arma::trace(moments));
    }

    return M;
}

// Likelihoods of the data on each side of each edge, with one row for each edge
// and one column for each state. Each row has its own scale.
//   below   data at the tips that descend from the edge, given the state at the
//           end of the edge
//   above   all the other tips and the root prior, together with the state at the
//           beginning of the edge
//
// Edges must be in pruningwise order: children come before their parents and
// siblings are next to each other. Nodes can have any number of children.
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
    arma::mat node_below(n_nodes, n_states, arma::fill::ones);
    arma::mat node_above(n_nodes, n_states);
    arma::mat above(n_edges, n_states);
    arma::mat below(n_edges, n_states);
    // same as "below", but given the state at the beginning of the edge
    arma::mat start(n_edges, n_states);
    int e, first, last, parent, child;

    node_below.head_rows(n_tips) = states;

    // From the tips to the root
    for (e=0; e<n_edges; e++) {
        parent = edge(e,0) - 1; // nodes start at 1 in R...
        child = edge(e,1) - 1;

        below.row(e) = node_below.row(child);
        start.row(e) = below.row(e) * tp.slice(e).t();
        node_below.row(parent) = rescale_likelihoods(node_below.row(parent) % start.row(e));
    }

    // From the root to the tips, one group of siblings (first to last) at a time
    node_above.row(edge(n_edges-1,0) - 1) = prior;

    for (last=n_edges-1; last>=0; last=first-1) {
        first = last;
        while (first > 0 && edge(first-1,0) == edge(last,0)) {
            first--;
        }

        // What is above an edge is what is above its parent and below its
        // siblings. Go through the siblings on the left, then on the right.
        arma::rowvec left = node_above.row(edge(last,0) - 1);
        for (e=first; e<=last; e++) {
            above.row(e) = left;
            left = rescale_likelihoods(left % start.row(e));
        }

        arma::rowvec right(n_states, arma::fill::ones);
        for (e=last; e>=first; e--) {
            above.row(e) = rescale_likelihoods(above.row(e) % right);
            right = rescale_likelihoods(right % start.row(e));

            child = edge(e,1) - 1;
            node_above.row(child) = rescale_likelihoods(above.row(e) * tp.slice(e));
        }
    }

    return List::create(Named("above") = above, Named("below") = below);
}
