#include <math.h>
#include <Rcpp.h>
using namespace Rcpp;

double hnum(int index,int base){

	double r = 0;
	double f = 1;
	int i = index;

	while(i >0){
		f = f / base;
		r = r + f * (i % base);
		i = floor(i / base);
	}
	return(r);
}

//' Generate a halton sequence from a base number
//' @param H the length of the halton sequnce
//' @param prime the base number used to construct the Halton sequence, defaults to 3
//' @param burn the number of elements to "burn" from the beginning of the halton sequence, defualts to 30
//' @export halton
// [[Rcpp::export]]
NumericVector halton(int H, int prime = 3, int burn = 30){

	// The initial element can't be less than 1
	if( burn < 0){
		burn = 0;
	}

	NumericVector out(H);

	int j;

	for(int i = 0 ; i < H ; i++){

		j = i + burn + 1;

		out[i] = hnum(j,prime);

	}
	return(out);

}

