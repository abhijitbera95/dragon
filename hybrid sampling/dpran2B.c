// Generates "double precision" random deviates
// written by Kevin E. Bassler 01/29/2022
//
// Version B uses 3 floating point deviates, instead of 2, 
// to construct the double precision deviate. 1/31/2022

// #include <stdio.h>        // standard io library

double dpran2B(long *idum)
{
    float ran2(long *idum);
    double v1, v2, v3, c1, c2;
    long l1, l2;
    long offset;

    offset = 10000;

    v1 = (double) ran2(idum);
    v2 = (double) ran2(idum);
    v3 = (double) ran2(idum);

//    fprintf(stderr,"v1 = %.14le, v2 = %.14le, v3 = %.14le \n",v1,v2,v3);
 
    l1 = (long) offset*v1;
    c1 = (double) l1;
    
//    fprintf(stderr,"l1 = %ld, c1 = %.8le \n",l1,c1);

    c1 += v2;

//    fprintf(stderr,"c1 + v2 = %.8le \n",c1);

    l2 = (long) offset*c1;
    c2 = (double) l2;

//    fprintf(stderr,"l2 = %ld, c2 = %.8le \n",l2,c2);

    c2 += v3;
    
//    fprintf(stderr,"c2 + v3 = %.8le \n",c2);

    v1 = c2/(offset*offset);

//    fprintf(stderr,"v1 = %.14le \n",v1);

    return v1;
}
