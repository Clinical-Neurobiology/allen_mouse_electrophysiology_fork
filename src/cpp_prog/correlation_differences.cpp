/**************************************************************
Purpose: - takes the r and n of two correlations and 
           tells you the probability of having such a difference
         - use the fisher r to z transform
Arguments: r1 n1 r2 n2
Compile:g++ -Wall -g -o correlation_differences correlation_differences.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:11.01.2010
***************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include <unistd.h> // gnu c library
#include "libelectro.h"
#include "../../config.h"
using namespace std;
/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  string prog_name=argv[0];
  int num_arg_needed=4;
  int non_opt_arguments; // given by the user
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "")) != -1)
    {
      switch (opt)
	{
	default : 
	  {
	    return 1;
	  }
	}
    }
  non_opt_arguments=argc-optind; // number of non-option argument required
  if ((non_opt_arguments) !=  num_arg_needed)
    {
      cerr << '\n';
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name<< " r_1 n_1 r_2 n_2\n";
      cerr <<"Here is an example: "<< prog_name << " 0.51 100 .10 101" << '\n';
      cerr << "The program returns the probability of having such a difference between two independent correlations\n";
      cerr << "Uses the Fisher transformation to z scores\n";
      cerr <<"output: z_score p_one_tailed p_two_tailed\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // variables for file names
  double r_1,r_2;
  int n_1,n_2; // number of pairs
  sscanf(argv[optind], "%lf", &r_1);
  sscanf(argv[optind+1], "%d", &n_1);
  sscanf(argv[optind+2], "%lf", &r_2);
  sscanf(argv[optind+3], "%d", &n_2);

  double z_1;
  double z_2;
  double z_diff;
  double se;
  double z; // to look at probability
  double prob;
  // get the z and se for the r score
  z_1=fisher_transformation_r_to_z(r_1);
  z_2=fisher_transformation_r_to_z(r_2);
  z_diff=sqrt((z_1-z_2)*(z_1-z_2));
  se=sqrt((1.0/(n_1-3)) + (1.0/(n_2-3)) );
  
  // now get the z score given the two z and the se
  z=z_diff/se;
  prob= z_score_to_probability(z);
  printf("%lf %.5e %.5e\n",z,prob,prob*2);
}
