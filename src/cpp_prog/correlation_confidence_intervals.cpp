/**************************************************************
Purpose: - take a r and n and print the confidence intervals
         - use the fisher r to z transform
Arguments: r n [-p <p_critical_value>]
Compile:g++ -Wall -g -o correlation_confidence_intervals wilcoxon_rank_sum_test.cpp ../../lib/libelectro.a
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
  bool with_p_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=2;
  int non_opt_arguments; // given by the user
  double significance_level=.05;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "p:")) != -1)
    {
      switch (opt)
	{
	case  'p':
	  {
	    with_p_opt=true;
	    significance_level=atof(optarg);
	    break;
	  }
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
      cerr << prog_name<< " r_value n [-p <significance_level>\n";
      cerr <<"Here is an example: "<< prog_name << " 0.51 100 -p 0.01" << '\n';
      cerr << '\n';
      cerr << "The program returns the r and confidence intervals for a given significance level\n";
      cerr <<"option -p, then give the significance level, default is 0.05\n";
      cerr <<"output: r interval\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // variables for file names
  double r;
  int n; // number of pairs
  sscanf(argv[optind], "%lf", &r);
  sscanf(argv[optind+1], "%d", &n);
  double z;
  double se;
  double z_for_significance_level;
  double confidence_interval;
  double upper_limit_z, lower_limit_z;
  double upper_limit_r, lower_limit_r;
  
  // get the z and se for the r score
  z=fisher_transformation_r_to_z(r);
  se=1/sqrt(n-3);
  
  // find the z value that has a probability smaller than significant level
  z_for_significance_level= probability_to_z_score(significance_level/2); // divided so that with both tails
  
  // get the confidence interval in normal distribution
  confidence_interval=z_for_significance_level*se;
  upper_limit_z=z+confidence_interval;
  lower_limit_z=z-confidence_interval;

  // transform all back in r values
  upper_limit_r=fisher_transformation_z_to_r(upper_limit_z);
  lower_limit_r=fisher_transformation_z_to_r(lower_limit_z);
  
  // cerr << z <<  " "
  //      << se << " "
  //      << z_for_significance_level << " "
  //      << confidence_interval << " "
  //      << upper_limit_z << " "
  //      << lower_limit_z << "\n"



  cout << r << " " << upper_limit_r << " " << lower_limit_r << '\n';
}
