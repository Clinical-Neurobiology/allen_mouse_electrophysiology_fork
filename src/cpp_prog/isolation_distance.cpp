/*************************************************************************************
Copyright (C) 2010 Kevin Allen
prog_name: isolation_distance
Purpose: calculate the isolation distance of a cluster from the spikes of other clusters
Arguments: clu_file fet_file electrode_no cell_list
Author: Kevin Allen
Date:11.12.2010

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

struct clu_dist_struct // structure to store the clu_id and mahalanobis distance for each spikes
{
  int clu;
  double distance;
};
// function to sort the spikes according to distance
int compare_clu_dist_struct (const void *a, const void *b)
{
  const struct clu_dist_struct *da = (const struct clu_dist_struct *) a;
  const struct clu_dist_struct  *db = (const struct clu_dist_struct *) b;

  if (da->distance<db->distance)
    {
      return -1;
    }
  if(da->distance==db->distance)
    {
      return 0;
    }
  if(da->distance>db->distance)
    {
      return 1;
    }
  return -2;
}

using namespace std;
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=3; // required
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
	   << " filebase electrode_no cell_list\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0409.clu.3 jc24-1404-0409.fet.3  cell_list" << '\n';
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // for file name
  string clu_file_name = argv[optind];
  string fet_file_name= argv[optind+1];
  string cell_file_name=argv[optind+2];

  // to store data from file
  int* cell;
  int *clu ;
  int **fet; // [columns][row]
  double **fet_c1; // for clu1
  double* fet_mean_c1;
  double* cm_diff_multiply_inv;
  double* diff_matrix;
  int n_spikes_c1;
  int n_spikes;
  int n_other_cluster;
  clu_dist_struct* struct_clu_dist;
  // number of lines or col in files, never change in program
  int clu_lines;
  int fet_lines;
  int cell_lines;
  int fet_columns;
  int num_cells; // first line of clu, modified as the program runs
 
  // read cell file
  if(! file_length(prog_name,cell_file_name, cell_lines))
    {
      return 1;
    }
  cell = new int [cell_lines];
  if(! read_one_column_file(prog_name, 
			    cell_file_name, 
			    cell, 
			    cell_lines))
    {
      delete[] cell;
      return 1;
    }
  // read the clu file
  if(! file_length(prog_name, clu_file_name, clu_lines))
    {
      delete[] cell;
      return 1;
    }
  clu  = new int[clu_lines-1];
  n_spikes=clu_lines-1;
  if(! read_clu_file(prog_name, clu_file_name, clu , clu_lines, num_cells))
    {
      delete[] cell;
      delete[] clu;
      return 1;
    }
  if(! file_length(prog_name, fet_file_name, fet_lines))
    {
      delete[] cell;
      delete[] clu;
      return 1;
    }
  if (fet_lines != clu_lines)
    {
      cerr << prog_name << ": the size of fet and clu files does not match\n"
	   << fet_lines << " " << clu_lines << '\n';
      delete[] cell;
      delete[] clu ;
      return 1;
    }
  if (! read_fisrt_value(prog_name, fet_file_name, fet_columns)) // assign fet_columns
    {
      delete[] cell;
      delete[] clu ;
      return 1; 
    }
  fet = new int *[fet_columns]; // allocate pointer for column
  for (int i = 0; i < fet_columns; i++)
    {
      fet[i] = new int[fet_lines-1]; // allocat echo column int for all rows
    }
  if(!read_fet_file(prog_name,fet_file_name,fet,fet_lines))
    {
      for (int i = 0; i < fet_columns; i++)
	{ delete [] fet[i]; }
      delete[] fet;
      delete[] cell;
      delete [] clu ;
      return 1; 
    }
  fet_mean_c1 = new double[fet_columns];
  diff_matrix= new double[fet_columns];
  cm_diff_multiply_inv = new double[fet_columns];
  
  // copy the clu array in the structure with clu and distance
  struct_clu_dist = new   clu_dist_struct[n_spikes];
  for (int i = 0; i < n_spikes; i++)
    {
      struct_clu_dist[i].clu=clu[i];
    }


 // get a fet arrays to store the features of the cell of interest
  fet_c1 = new double *[fet_columns]; // allocate pointer for column
  for (int i = 0; i < fet_columns; i++)
    {
      fet_c1[i] = new double[n_spikes]; // allocat echo column int for all rows
    }

  // for each cell
  int i,j,k;
  for (i = 0; i <cell_lines;i++)
    {
      // step 1: get the features of spikes from the cell
      n_spikes_c1=0;
      for (j = 0; j < n_spikes;j++)
	{
	  if(clu[j]==cell[i])
	    {
	      for (k=0; k < fet_columns;k++)
		{
		  fet_c1[k][n_spikes_c1]=fet[k][j] ;
		}
	      n_spikes_c1++;
	    }
	}
      // step 2: get the mean for each feature for the cell
      for (k=0; k < fet_columns;k++)
	{
	  fet_mean_c1[k]=mean(n_spikes_c1,fet_c1[k],-1.0);
	}
      
      // step 3: calculate the covariance matrix
      MatDoub_IO cm_c1(fet_columns,fet_columns);
      for (int fet1=0; fet1<fet_columns;fet1++)
	{
	  for (int fet2=0; fet2<fet_columns;fet2++)
	    {
	      cm_c1[fet1][fet2]=0;
	      for (j=0; j < n_spikes_c1;j++)
		{
		  cm_c1[fet1][fet2]+= (fet_c1[fet1][j]-fet_mean_c1[fet1])  * (fet_c1[fet2][j]-fet_mean_c1[fet2])  /n_spikes_c1; 
		}
	    }
	}
      
      // step 4: get the inverse of the cm_old matrix
      gaussj(cm_c1);
      
      // for each spike, calculate the mahalanobis distance
      for (j = 0; j < n_spikes;j++)
	{
	  // get the difference of the spike from mean of cluster for all feature
	  for (k=0; k < fet_columns;k++)
	    {
	      diff_matrix[k]=fet[k][j] -fet_mean_c1[k];
	    }
	  // multiply the inverse matrix with the diff_matrix
	  for (int k = 0; k < fet_columns;k++)
	    {
	      cm_diff_multiply_inv[k]=0;
	      for (int l = 0 ; l < fet_columns;l++)
		{
		  cm_diff_multiply_inv[k]+=cm_c1[k][l]*diff_matrix[l];
		}
	    }
	  // multiply the above results with the  diff matrix
	  struct_clu_dist[j].distance=0;
	  for (int k = 0; k < fet_columns;k++)
	    {
	      struct_clu_dist[j].distance+=cm_diff_multiply_inv[k]*diff_matrix[k]; // this is the square of mahalanobis distance
	    }
	}
      // sort the clu and mahalanobis_distance array according to the mahalanobis value
      qsort(struct_clu_dist,n_spikes,sizeof(struct clu_dist_struct), compare_clu_dist_struct);
      
      // get distance at which there are as many spikes from other cluster as spikes from the current cluster
      n_other_cluster=0;
      for (j = 0; j < n_spikes;j++)
	{
	  if(struct_clu_dist[j].clu!=cell[i])
	    {
	      n_other_cluster++;
	    }
	  if(n_other_cluster>n_spikes_c1)
	    {
	      cout << cell[i] << " " << struct_clu_dist[j].distance << '\n';
	      break;
	    }
	}
      //it means that there were more spike in the cluster than foreign spikes, output invalid value
      if(n_other_cluster<=n_spikes_c1)
	cout << cell[i] << " " << -1.0 << '\n';
    }
  
  /// free memory
  delete[] struct_clu_dist;
  delete[] clu ;
  delete[] cell;
  for (int i = 0; i < fet_columns; i++)
    { delete [] fet[i]; }
  delete[] fet;
 
  for (int i = 0; i < fet_columns; i++)
    { delete [] fet_c1[i]; }
  delete[] fet_c1;
  
  delete[] diff_matrix;
  delete[] cm_diff_multiply_inv;
  delete[] fet_mean_c1;
  return 1;
}
