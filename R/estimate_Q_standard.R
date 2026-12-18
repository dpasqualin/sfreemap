# Functions below estimate, or just use, the transition matrix Q. They receive:
#   states  matrix with one row for each tip and one column for each state, as
#           returned by build_states_matrix

# Return the transition matrix Q calculated empirically
Q_empirical <- function(tree, states, prior, model, tol, omp) {

    if (ncol(states) < 2) {
        stop("'Q' can't be estimated because all tips have the same state.", call.=FALSE)
    }

    pars <- getPars(tree, states, model, Q=NULL, tol, omp)

    # Set prior (pi)
    prior <- root_prior(prior, colnames(states), pars$Q)

    return (list(Q=pars$Q, prior=prior, logL=pars$loglik))

}

# Return the transition matrix Q if it has been passed as a matrix
Q_matrix <- function(tree, states, Q, model, prior, tol, omp) {

    pars <- getPars(tree, states, model, Q=Q, tol, omp)

    # Set the priors
    prior <- root_prior(prior, colnames(states), Q)

    return (list(Q=Q, prior=prior, logL=pars$loglik))
}

# Return the transition matrix Q calculated using a markov chain
Q_mcmc <- function(tree, states, prior, model, gamma_prior, tol, burn_in, sample_freq, vQ, n_simulations, omp) {

    if (ncol(states) < 2) {
        stop("'Q' can't be estimated because all tips have the same state.", call.=FALSE)
    }

    # Define prior
    if (gamma_prior$use.empirical) {
        qq <- apeAce(tree, states, model, omp)$rates
        gamma_prior$alpha <- qq * gamma_prior$beta
    }

    XX <- mcmcQ(tree, states, model, tol, ncol(states), burn_in, sample_freq, n_simulations, vQ, gamma_prior, omp)

    # Set one prior (pi) for each sampled Q
    return (lapply(XX, function(x) {
        list(Q=x$Q, prior=root_prior(prior, colnames(states), x$Q), logL=x$loglik)
    }))
}


# These are mostly helper functions honestly stolen and slightly changed from phytools.
# We had to copy them because they are not exported.

# PHYTOOLS
# get pars
# written by Liam J. Revell 2013
#   logL    function returned by tree_likelihood. Give it when calling this many
#           times for the same tree and states, so it is created only once
getPars<-function(tree,xx,model,Q,tol,omp=1,logL=NULL){
    XX<-apeAce(tree,xx,model,omp,fixedQ=Q,logL=logL)
    m<-ncol(xx)
    II<-XX$index.matrix
    lvls<-XX$states
    if(any(XX$rates<tol)){
        #message(paste("\nWarning: some elements of Q not numerically distinct from 0; setting to",tol,"\n"))
        XX$rates[XX$rates<tol]<-tol
    }
    Q<-matrix(XX$rates[II],m,m,dimnames=list(lvls,lvls))
    diag(Q)<--rowSums(Q,na.rm=TRUE)
    return(list(Q=Q,loglik=XX$loglik))
}

# PHYTOOLS
# function uses numerical optimization to solve for the stationary distribution
# written by Liam J. Revell 2013
statdist <- function(Q){
    foo <- function(theta,Q){
        Pi<-c(theta[1:(nrow(Q)-1)],1-sum(theta[1:(nrow(Q)-1)]))
        sum((Pi%*%Q)^2)
    }
    k<-nrow(Q)
    if (nrow(Q)>2) {
        fit <- optim(rep(1/k,k-1), foo, Q=Q, control=list(reltol=1e-16))
        return(setNames(c(fit$par[1:(k-1)], 1-sum(fit$par[1:(k-1)])), rownames(Q)))
    } else {
        fit<-optimize(foo,interval=c(0,1),Q=Q)
        return(setNames(c(fit$minimum,1-fit$minimum),rownames(Q)))
    }
}

# function for conditional likelihoods at nodes, from ace(...,type="discrete")
# modified (only very slightly) from E. Paradis et al. 2013
apeAce <- function(tree,x,model,omp,fixedQ=NULL,logL=NULL){
    ip<-0.1
    if(is.matrix(x)){
        x<-x[tree$tip.label,,drop=FALSE]
        nl<-ncol(x)
        lvls<-colnames(x)
    } else {
        x<-x[tree$tip.label]
        if(!is.factor(x)) x<-factor(x)
        nl<-nlevels(x)
        lvls<-levels(x)
        x<-as.integer(x)
    }
    if(is.null(fixedQ)){
        if(is.character(model)){
            rate<-matrix(NA,nl,nl)
            if(model=="ER") np<-rate[]<-1
            if(model=="ARD"){
                np<-nl*(nl-1)
                rate[col(rate)!=row(rate)]<-1:np
            }
            if (model=="SYM") {
                np<-nl*(nl-1)/2
                sel<-col(rate)<row(rate)
                rate[sel]<-1:np
                rate<-t(rate)
                rate[sel]<-1:np
            }
        } else {
            if(ncol(model)!=nrow(model)) stop("the matrix given as 'model' is not square")
            if(ncol(model)!=nl) stop("the matrix 'model' must have as many rows as the number of categories in 'x'")
            rate<-model
            np<-max(rate)
        }
        Q<-matrix(0,nl,nl)
    } else {
        rate<-matrix(NA,nl,nl)
        np<-nl*(nl-1)
        rate[col(rate)!=row(rate)]<-1:np
        Q<-fixedQ
    }
    index.matrix<-rate
    tmp<-cbind(1:nl,1:nl)
    index.matrix[tmp]<-NA
    rate[tmp]<-0
    rate[rate==0]<-np+1
    if(!is.matrix(x)) x<-1*outer(x,1:nl,"==")
    if(is.null(logL)) logL<-tree_likelihood(tree,x,omp)

    dev<-function(p,fixedQ=NULL){
        if(any(is.nan(p))||any(is.infinite(p))) return(1e+50)
        if(is.null(fixedQ)){
            Q[]<-c(p,0)[rate]
            diag(Q)<--rowSums(Q)
        } else Q<-fixedQ
        dev<--2*logL(Q)
        if(is.na(dev)) Inf else dev
    }
    if(is.null(fixedQ)){
        out <- nlminb(rep(ip, length.out = np), function(p) dev(p),
                      lower = rep(0, np), upper = rep(1e50, np))
        obj<-list()
        obj$loglik <- -out$objective/2
        obj$rates <- out$par
        obj$index.matrix <- index.matrix
        obj$states<-lvls
    } else {
        out<-dev(rep(ip,length.out=np),fixedQ=Q)
        obj<-list()
        obj$loglik<--out/2
        obj$rates<-fixedQ[match(1:np,index.matrix)]
        obj$index.matrix<-index.matrix
        obj$states<-lvls
    }
    return(obj)
}

# PHYTOOLS
# mcmc for Q used in Q="mcmc"
# written by Liam J. Revell 2013
mcmcQ<-function(tree,xx,model,tol,m,burnin,samplefreq,nsim,vQ,prior,omp){
    update<-function(x){
        ## x<-exp(log(x)+rnorm(n=np,mean=0,sd=sqrt(vQ)))
        x<-abs(x+rnorm(n=np,mean=0,sd=sqrt(vQ)))
        return(x)
    }
    # get model matrix
    if(is.character(model)){
        rate<-matrix(NA,m,m)
        if(model=="ER"){
            np<-rate[]<-1
            diag(rate)<-NA
        }
        if(model=="ARD"){
            np<-m*(m-1)
            rate[col(rate)!=row(rate)]<-1:np
        }
        if (model=="SYM") {
            np<-m*(m-1)/2
            sel<-col(rate)<row(rate)
            rate[sel]<-1:np
            rate<-t(rate)
            rate[sel]<-1:np
        }
    } else {
        if(ncol(model)!=nrow(model)) stop("the matrix given as 'model' is not square")
        if(ncol(model)!=m) stop("the matrix 'model' must have as many rows as the number of categories in 'x'")
        rate<-model
        np<-max(rate)
    }
    logL<-tree_likelihood(tree,xx[tree$tip.label,,drop=FALSE],omp)
    # burn-in
    p<-rgamma(np,prior$alpha,prior$beta)
    Q<-matrix(p[rate],m,m)
    diag(Q)<--rowSums(Q,na.rm=TRUE)
    yy<-getPars(tree,xx,model,Q,tol,omp,logL)
    #cat("Running MCMC burn-in. Please wait....\n")
    for(i in 1:burnin){
        pp<-update(p)
        Qp<-matrix(pp[rate],m,m)
        diag(Qp)<--rowSums(Qp,na.rm=TRUE)
        zz<-getPars(tree,xx,model,Qp,tol,omp,logL)
        p.odds<-exp(zz$loglik+sum(dgamma(pp,prior$alpha,prior$beta,log=TRUE))-
            yy$loglik-sum(dgamma(p,prior$alpha,prior$beta,log=TRUE)))
        if(p.odds>=runif(n=1)){
            yy<-zz
            p<-pp
        }
    }
    # now run MCMC generation, sampling at samplefreq
    #cat(paste("Running",samplefreq*nsim,"generations of MCMC, sampling every",samplefreq,"generations. Please wait....\n"))
    XX<-vector("list",nsim)
    for(i in 1:(samplefreq*nsim)){
        pp<-update(p)
        Qp<-matrix(pp[rate],m,m)
        diag(Qp)<--rowSums(Qp,na.rm=TRUE)
        zz<-getPars(tree,xx,model,Qp,tol,omp,logL)
        p.odds<-exp(zz$loglik+sum(dgamma(pp,prior$alpha,prior$beta,log=TRUE))-
            yy$loglik-sum(dgamma(p,prior$alpha,prior$beta,log=TRUE)))
        if(p.odds>=runif(n=1)){
            yy<-zz
            p<-pp
        }
        if(i%%samplefreq==0){
            Qi<-matrix(p[rate],m,m)
            diag(Qi)<--rowSums(Qi,na.rm=TRUE)
            XX[[i/samplefreq]]<-getPars(tree,xx,model,Qi,tol,omp,logL)
        }
    }
    return(XX)
}
