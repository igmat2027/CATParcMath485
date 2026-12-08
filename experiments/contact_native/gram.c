/* Specialized translation of Yanming Li's MSGLassoV2.c (GPL >= 2),
   FanY4098/MSGLasso 9ba6afb105a8831e13ac698a725167744c5f688c.
   One response group, disjoint predictor blocks, lam1=0, zero start.
   Keep upstream update order, thresholding and stopping semantics. */
#include <R.h>
#include <math.h>
#include <string.h>

static double shrink(double x, double t) {
    return copysign(fmax(0., fabs(x) - t), x);
}

void contact_gram(double *gram, int *width, int *cols, int *P, int *target,
                  int *Q, int *N, int *sizes, int *G, double *lambda,
                  double *beta, int *touched, int *iterations) {
    const int p = *P, q = *Q, n = *N, d = *width;
    // The gradient includes all coefficient changes that upstream applies to E.
    double *grad = (double *) R_alloc(p*q, sizeof(double));
    double *soft = (double *) R_alloc(p*q, sizeof(double));
    double *old = (double *) R_alloc(p*q, sizeof(double));
    double *gnorm = (double *) R_alloc(*G, sizeof(double));
    double *snorm = (double *) R_alloc(*G, sizeof(double));
    int start = 0;
    for (int g=0; g<*G; ++g) {
        double sum = 0.;
        for (int k=start; k<start+sizes[g]; ++k)
            for (int l=0; l<q; ++l) {
                int idx=k+l*p;
                grad[idx]=gram[cols[k]+d*target[l]];
                soft[idx]=shrink(grad[idx]/n,1.);
                // GRgrps uses 999 as its end marker, even for feature index 999.
                if (!(start<=999 && k>=999)) sum += soft[idx]*soft[idx];
            }
        snorm[g]=sqrt(sum);
        gnorm[g]=0.;
        start += sizes[g];
    }
    for (*iterations=0; *iterations<10000; ) {
        memcpy(old,beta,p*q*sizeof(double));
        start=0;
        for (int g=0; g<*G; ++g) {
            // UpdateBeta stores the group weight in an int.
            double pen = (int)sqrt((double)sizes[g]*q) * lambda[g];
            for (int k=start; k<start+sizes[g]; ++k) {
                const double *column=gram+d*cols[k];
                double norm=column[cols[k]];
                for (int l=0; l<q; ++l) {
                    int idx=k+l*p;
                    double prev=beta[idx], v=grad[idx]+prev*norm;
                    double other=sqrt(fmax(0.,gnorm[g]*gnorm[g]-prev*prev));
                    int inactive=(snorm[g]<=pen || other<.01);
                    double next=inactive ? shrink(v,n*pen)/norm : v/(norm+n*pen/gnorm[g]);
                    double s=shrink(v/n,inactive ? pen : 0.);
                    gnorm[g]=sqrt(fmax(0.,gnorm[g]*gnorm[g]+next*next-prev*prev));
                    snorm[g]=sqrt(fmax(0.,snorm[g]*snorm[g]+s*s-soft[idx]*soft[idx]));
                    soft[idx]=s;
                    beta[idx]=next;
                    if (next!=prev) {
                        touched[g]=1;
                        double delta=prev-next;
                        double *h=grad+l*p;
                        for (int u=0; u<p; ++u) h[u] += delta*column[cols[u]];
                    }
                }
            }
            start+=sizes[g];
        }
        start=0;
        for (int g=0; g<*G; ++g) {
            if (snorm[g]<=sqrt((double)sizes[g]*q)*lambda[g]) {
                for (int k=start; k<start+sizes[g] && k!=999; ++k)
                    for (int l=0; l<q; ++l) beta[k+l*p]=0.;
                gnorm[g]=0.;
            }
            start+=sizes[g];
        }
        double change=0.;
        for(int k=0;k<p*q;++k) change=fmax(change,fabs(beta[k]-old[k]));
        ++*iterations;
        if (change<=1e-4) break;
        R_CheckUserInterrupt();
    }
}
