// Analysis of anomalous scaling of time series, Major Version 5 
// by Kevin E Bassler,  Jan 29, 2022
//
// Program output functions that scale with the four different exponents, at intervals of 3 points per decade
//
// This program uses a double precision RNG
//
// Version B uses dpran2B, written 01/31/22
//
// Version 1-coupledCTRW considers the ggeneralized continuous time random walk with power law distributed waiting times
// and coupled movements in random positive or negative direction of distance equal to step duration.
// Three exponents consistant with the 2018 work of Albers and Radons. July 28, 2019.
//
// outputs values with errorbars of sqrt(<X^2>), <Y>/sqrt(t), t*sqrt(<Z>)/<Y>, and sqrt(W).
// W = EATAMSD.
// These functions should scale as t^H, t^M, t^L, and t^J, respectively. 
//
// Uses a waiting power-law time distribution, which has a time scale, but not a short time cutoff.
// Saves velocities


#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define NRANSI
#include "my_nrutil.h"
#define SWAP(a,b) {temp=(a);(a)=(b);(b)=temp;}

float ran2(long *idum);
double dpran2B(long *idum);
double dpgasdev(long *idum);
double powlawdevd(long *idum, double alpha, double tsmin);
double powlawdevdrev(long *idum, double alpha, double tsmin);
double calcW(long t, long tdelay, double v[]);
double calcmean(long s, double v[]);
double calcstderr(long s, double v[], double mean);

int main(int argc, char *argv[]){
  
  long p, t, k, m;
  long seed;
  long ndatapts;
  int ddd, dir;

  long ensemblesize, tinc;
  double a;
  double dt;
  double *delta, *X, *Y, *Z, *vel;
  double **DX2, **DY, **DZ, **DW;

  double gamma, nu, eta, tsmin;
  double jumptime, jumpstarttime, jumpendtime;
  double position, jumpstartposition, jumpendposition, incstartposition;
  double jumpvelocity;
  double sqrdt, nsigma;
  double W;	
  double mX2, mY, mZ, mW;
  double STDERRmX2, STDERRmY, STDERRmZ, STDERRmW;
  double avg, err;
  char outputrootname[100];
  char mX2output[100], mYoutput[100], mZoutput[100], mWoutput[100], veloutput[100];
  FILE *outfile1, *outfile2, *outfile3, *outfile4, *outfile5, *outfile6;

  if (argc == 11){
    ensemblesize = atol(argv[1]);
    gamma = atof(argv[2]);		// power of waiting time distribution
    nu = atof(argv[3]);		// power of waiting time distribution
    eta = atof(argv[4]);		// power of waiting time distribution
    tsmin = atof(argv[5]);		// minimum waiting time
    dt = atof(argv[6]);
    tinc = atol(argv[7]);
    seed = atol(argv[8]);
    nsigma = atof(argv[9]);
  } else {
    fprintf(stderr,"\n Initialization error:\n");
    fprintf(stderr,"Usage: stochscal.x ensemblesize alpha beta ts0 dt tinc seed nsigma outputrootname \n");
    fprintf(stderr,"where: \n");
    fprintf(stderr,"      ensemblesize = number of stochastic processes simulated (positive integer) \n");
    fprintf(stderr,"      gamma = waiting time distribution tails ~ t^(-1-gamma) (0 < alpha < 2) \n");
    fprintf(stderr,"      nu = step size distribution ~ tau^(nu)  \n");
    fprintf(stderr,"      eta = velocity ~ v^(nu-eta)  \n");
    fprintf(stderr,"      ts0 = scale parameter for waiting time (posative real number) \n");
    fprintf(stderr,"      dt = size of time steps (positive real number) \n");
    fprintf(stderr,"      tinc = number of increments (positive integer) \n");
    fprintf(stderr,"      seed = random number seed (large negative integer) \n");
    fprintf(stderr,"      nsigma = number of sigmas used for reporting statistical error (real number) \n");
    fprintf(stderr,"      outputrootname = root name for output files (string) \n");
    return 1;
  }
  strcpy(mX2output,argv[10]);
  strcat(mX2output,"-wX.d");
  strcpy(mYoutput,argv[10]);
  strcat(mYoutput,"-mY.d");
  strcpy(mZoutput,argv[10]);
  strcat(mZoutput,"-mZ.d");
  strcpy(mWoutput,argv[10]);
  strcat(mWoutput,"-mW.d");
  strcpy(veloutput,argv[10]);
  strcat(veloutput,"-vel.d");

  ndatapts = 3*log10(tinc);

  delta = dvector(0,tinc-1);
  X = dvector(0,tinc);
  Y = dvector(0,tinc);
  Z = dvector(0,tinc);
  vel = dvector(0,tinc-1);

  DX2 = dmatrix(0,ndatapts-1,1,ensemblesize);
  DY = dmatrix(0,ndatapts-1,1,ensemblesize);
  DZ = dmatrix(0,ndatapts-1,1,ensemblesize);
  DW = dmatrix(0,ndatapts-1,1,ensemblesize);

  outfile5 = fopen(veloutput,"w");
  sqrdt = sqrt(dt);
  outfile6=fopen("random_number.txt","w");
  for (p=1; p<=100000000; ++p){
    a=powlawdevd(&seed,1.0,tsmin);
    fprintf(outfile6,"%.14le\n",a);
  }
  for (p=1; p<=ensemblesize; ++p) {
    jumpendtime = 0.0;
    jumpendposition = 0.0;
    incstartposition = 0.0;
    t = 0;
    m =0;
    do {
      if (m%2==1)
      {
        jumpstarttime = jumpendtime;
      jumptime = powlawdevd(&seed,gamma,tsmin);
      jumpendtime = jumpstarttime + jumptime;
      ddd = 2*ran2(&seed);
//      ddd = 2*dpran2(&seed);
      dir = 2*ddd - 1;
      jumpstartposition = jumpendposition;
      jumpendposition = jumpstartposition + dir*pow(jumptime,nu);
      jumpvelocity = dir*pow(jumptime,nu-eta);
      m=m+1;
      while(((t+1.0)*dt < jumpendtime)&&(t<tinc)){
        position = jumpstartposition + jumpvelocity*pow((t+1.0)*dt - jumpstarttime,eta);
        delta[t] = position - incstartposition;
	vel[t] = jumpvelocity;
	incstartposition = position;
	++t;
      }
      }
      else{
      jumpstarttime = jumpendtime;
      jumptime = powlawdevd(&seed,0.6,tsmin);
      jumpendtime = jumpstarttime + jumptime;
      ddd = 2*ran2(&seed);
//      ddd = 2*dpran2(&seed);
      dir = 2*ddd - 1;
      jumpstartposition = jumpendposition;
      jumpendposition = jumpstartposition + dir*pow(jumptime,nu);
      jumpvelocity = dir*dpgasdev(&seed);
      m=m+1;
      while(((t+1.0)*dt < jumpendtime)&&(t<tinc)){
        position = jumpstartposition;
        delta[t] = position - incstartposition;
	vel[t] = 0;
	incstartposition = position;
	++t;
      }}
    } while(t<tinc);

//    for (k=0; k<ndatapts-1; ++k){
//    k=2;
//      t = pow(10.0,(k+1)/3.0);
      t = 1000;
      fprintf(outfile5,"%le ",vel[t]);
//      k=ndatapts-4;
//      t = pow(10.0,(k+1)/3.0);
      t = 1010;
      fprintf(outfile5,"%le ",vel[t]);
//    }
    fprintf(outfile5,"\n");

//    for (t=0; t<tinc; ++t) delta[t] = sqrdt*gasdevd(&seed);    // Generate stochastic process. Change this line if other process desired.
    X[0] = 0.0;
    Y[0] = 0.0;
    Z[0] = 0.0;
    for (t=0; t<tinc; ++t) {
      X[t+1] = X[t] + delta[t];
      Y[t+1] = Y[t] + sqrdt*fabs(delta[t]);
      Z[t+1] = Z[t] + delta[t]*delta[t];
    }
    for (k=0; k<ndatapts; ++k){
      t = pow(10.0,(k+1)/3.0);
      DX2[k][p] = X[t]*X[t];
      DY[k][p] = Y[t];
      DZ[k][p] = Z[t];
      W = calcW(tinc,t,X);
      DW[k][p] = W;
    }
  }
  fclose(outfile5);

  outfile1 = fopen(mX2output,"w");
  outfile2 = fopen(mYoutput,"w");
  outfile3 = fopen(mZoutput,"w");
  outfile4 = fopen(mWoutput,"w");
  for (k=0; k<ndatapts; ++k){
    t = pow(10.0,(k+1)/3.0);
    mX2 = calcmean(ensemblesize,DX2[k]);
    STDERRmX2 = calcstderr(ensemblesize,DX2[k],mX2);
    avg = sqrt(mX2);
    err = STDERRmX2/(2*avg);
    fprintf(outfile1,"%le %le %le\n",dt*t,avg,nsigma*err);
    mY = calcmean(ensemblesize,DY[k]);
    STDERRmY = calcstderr(ensemblesize,DY[k],mY);
    fprintf(outfile2,"%le %le %le\n",dt*t,mY/sqrt(1.0*t),nsigma*STDERRmY/sqrt(1.0*t));
    mZ = calcmean(ensemblesize,DZ[k]);
    STDERRmZ = calcstderr(ensemblesize,DZ[k],mZ);
    avg = sqrt(mZ);
    err = STDERRmZ/(2*avg);
    fprintf(outfile3,"%le %le %le\n",dt*t,t*avg/mY,nsigma*t*(mY*err+avg*STDERRmY)/(mY*mY));
    mW = calcmean(ensemblesize,DW[k]);
    STDERRmW = calcstderr(ensemblesize,DW[k],mW);
    avg = sqrt(mW);
    err = STDERRmW/(2*avg);
    fprintf(outfile4,"%le %le %le\n",dt*t,avg,nsigma*err);
  }
  fclose(outfile1);
  fclose(outfile2);
  fclose(outfile3);
  fclose(outfile4);
  fclose(outfile6);
  free_dvector(delta,0,tinc-1);
  free_dvector(X,0,tinc);
  free_dvector(Y,0,tinc);
  free_dvector(Z,0,tinc);
  free_dvector(vel,0,tinc-1);

  free_dmatrix(DX2,0,ndatapts-1,1,ensemblesize);
  free_dmatrix(DY,0,ndatapts-1,1,ensemblesize);
  free_dmatrix(DZ,0,ndatapts-1,1,ensemblesize);
  free_dmatrix(DW,0,ndatapts-1,1,ensemblesize);

  return 0;
}

double calcW(long t, long tdelay, double v[])     // Calculate the TAMSD 
{
  double MSD;
  long s;
 
  MSD = 0.0;

  for (s=0; s<t-tdelay; ++s){
    MSD += (v[s+tdelay] - v[s])*(v[s+tdelay] - v[s]);
  }

  return MSD/(t-tdelay);
}

double calcmean(long s, double v[])
{
  long t;
  double mean;

  mean = 0.0;
  for (t=1; t<=s; ++t) mean += v[t];

  return mean/s;
}

double calcstderr(long s, double v[], double mean)
{
  long t;
  double var;

  var = 0.0;
  for (t=1; t<=s; ++t) var += (v[t]-mean)*(v[t]-mean);
  var /= 1.0*s;

  return sqrt(var/(s-1.0));
}

void hpsortd(unsigned long n, double ra[])
{
	unsigned long i,ir,j,l;
	double rra;

	if (n < 2) return;
	l=(n >> 1)+1;
	ir=n;
	for (;;) {
		if (l > 1) {
			rra=ra[--l];
		} else {
			rra=ra[ir];
			ra[ir]=ra[1];
			if (--ir == 1) {
				ra[1]=rra;
				break;
			}
		}
		i=l;
		j=l+l;
		while (j <= ir) {
			if (j < ir && ra[j] < ra[j+1]) j++;
			if (rra < ra[j]) {
				ra[i]=ra[j];
				i=j;
				j <<= 1;
			} else j=ir+1;
		}
		ra[i]=rra;
	}
}


double dpgasdev(long *idum)
{
	double dpran2B(long *idum);
	static int iset=0;
	static double gset;
	double fac,rsq,v1,v2;

	if  (iset == 0) {
		do {
			v1=2.0*dpran2B(idum)-1.0;
			v2=2.0*dpran2B(idum)-1.0;
			rsq=v1*v1+v2*v2;
		} while (rsq >= 1.0 || rsq == 0.0);
		fac=sqrt(-2.0*log(rsq)/rsq);
		gset=v1*fac;
		iset=1;
		return v2*fac;
	} else {
		iset=0;
		return gset;
	}
}

double powlawdevd(long *idum, double alpha, double tsmin)
{
	double dpran2B(long *idum);
	double u;

	u = dpran2B(idum);

	return tsmin/pow(1.0-u,1.0/alpha);
}

double powlawdevdrev(long *idum, double alpha, double tsmin)
{
	double dpran2B(long *idum);
	double u;

	u = dpran2B(idum);

	return tsmin*(pow(1.0-u,-1.0/alpha)-1.0);
}
