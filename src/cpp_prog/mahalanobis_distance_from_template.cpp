/*************************************************************************************
Copyright (C) 2011 Kevin Allen
prog_name: isolation_distance
Purpose: calculate the mahalanobis distance from a template
Usage: to decide if a cell is a pyramidal cell or not.
Arguments: list_of_features_for_which_to_calculate_distance template
Author: Kevin Allen
Date:07.03.2011

**********************************************************************************/
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <unistd.h>
#include "libelectro.h"
#include "../../config.h"
#include "../lib/nr3.h"
#include "../lib/gaussj.h"

using namespace std;
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=2; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  int opt; // to get the option
  // gnu getopt function to get the options 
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
      cerr << prog_name
	   << " file1 file2\n";
      cerr << "file1: list of data points for which the mahalanobis distance will be calculated\n";
      cerr << "file2: list of data points from which the distance is calculated\n"; 
      cerr <<"Here is an example: "<< prog_name << " file1 file2\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // for file name
  string file1_name = argv[optind];
  string file2_name= argv[optind+1];

  double **fet; // [columns][row]  // for file1
  double **fet_file2; // for file2
  double* fet_file2_mean;
  double* cm_diff_multiply_inv;
  double* diff_matrix;

  // number of lines or col in files, never change in program
  int file1_lines;
  int file2_lines;
  int fet_columns_file1;
  int fet_columns_file2;

  double mahalanobis_distance;

  // read the first fet file
  if (! file_num_columns(prog_name,file1_name,fet_columns_file1))
    {
      return 1;
    }
  if(! file_length(prog_name, file1_name, file1_lines))
    {
      return 1;
    }
  fet = new double *[fet_columns_file1]; // allocate pointer for column
  for (int i = 0; i < fet_columns_file1; i++)
    {
      fet[i] = new double[file1_lines]; // allocat echo column int for all rows
    }

  if(!read_file_x_columns(prog_name,file1_name,fet_columns_file1,fet,file1_lines))
    {
      for (int i = 0; i < fet_columns_file1; i++)
	{ delete [] fet[i]; }
      delete[] fet;
      return 1; 
    }

  // read the second fet file
  if (! file_num_columns(prog_name,file2_name,fet_columns_file2))
    {
      return 1;
    }
  if(! file_length(prog_name, file2_name, file2_lines))
    {
      return 1;
    }
  fet_file2 = new double *[fet_columns_file2]; // allocate pointer for column
  for (int i = 0; i < fet_columns_file2; i++)
    {
      fet_file2[i] = new double[file2_lines]; // allocat echo column int for all rows
   }
  if(!read_file_x_columns(prog_name,file2_name,fet_columns_file2,fet_file2,file2_lines))
    {
      for (int i = 0; i < fet_columns_file2; i++)
	{ delete [] fet_file2[i]; }
      delete[] fet_file2;
      return 1; 
    }
  
  // check that file1 and file2 have the same number of columns
  if (fet_columns_file1!= fet_columns_file2)
    {
      cerr << prog_name << ": fet_columns_file1 != fet_columns_file2\n";
      cerr << fet_columns_file1 << " " << fet_columns_file2 <<'\n';
      for (int i = 0; i < fet_columns_file1; i++)
	{ delete [] fet[i]; }
      delete[] fet;
      for (int i = 0; i < fet_columns_file2; i++)
	{ delete [] fet_file2[i]; }
      delete[] fet_file2;
    }

  fet_file2_mean = new double[fet_columns_file1];
  diff_matrix= new double[fet_columns_file1];
  cm_diff_multiply_inv = new double[fet_columns_file1];
  

  int j,k;
  // step 1: get the mean for each feature in file2
  for (k=0; k < fet_columns_file1;k++)
    {
      fet_file2_mean[k]=mean(file2_lines,fet_file2[k],-1.0);
    }
  
  // step 2: calculate the covariance matrix
  MatDoub_IO cm_c1(fet_columns_file1,fet_columns_file1);
  for (int fet1=0; fet1<fet_columns_file1;fet1++)
    {
      for (int fet2=0; fet2<fet_columns_file1;fet2++)
	{
	  cm_c1[fet1][fet2]=0;
	  for (j=0; j < file2_lines;j++)
	    {
	      cm_c1[fet1][fet2]+= (fet_file2[fet1][j]-fet_file2_mean[fet1])  * (fet_file2[fet2][j]-fet_file2_mean[fet2])  /file2_lines; 
	    }
	}
    }

  // step 4: get the inverse of the cm_old matrix
  gaussj(cm_c1);
  
  // for each line in file 1, calculate the mahalanobis distance
  for (j = 0; j < file1_lines;j++)
    {
      // get the difference of the clu from mean of cluster for all feature
      for (k=0; k < fet_columns_file1;k++)
	{
	  diff_matrix[k]=fet[k][j] -fet_file2_mean[k];
	}
      // multiply the inverse matrix with the diff_matrix
      for (int k = 0; k < fet_columns_file1;k++)
	{
	  cm_diff_multiply_inv[k]=0;
	  for (int l = 0 ; l < fet_columns_file1;l++)
	    {
	      cm_diff_multiply_inv[k]+=cm_c1[k][l]*diff_matrix[l];
	    }
	}
      // multiply the above results with the diff matrix
      mahalanobis_distance=0;
      for (int k = 0; k < fet_columns_file1;k++)
	{
	  mahalanobis_distance+=cm_diff_multiply_inv[k]*diff_matrix[k]; // this is the square of mahalanobis distance
	}
      if (mahalanobis_distance <0)
	{
	  cerr << prog_name << " mahalanobis distance equals " << mahalanobis_distance << '\n';
	  cerr << "negative distance is impossible\n";
	}
      cout << mahalanobis_distance << '\n';
    }
  
  
  /// free memory
  for (int i = 0; i < fet_columns_file1; i++)
    { delete [] fet[i]; }
  delete[] fet;
  for (int i = 0; i < fet_columns_file2; i++)
    { delete [] fet_file2[i]; }
  delete[] fet_file2;
  
  delete[] diff_matrix;
  delete[] cm_diff_multiply_inv;
  delete[] fet_file2_mean;
  return 1;
}
