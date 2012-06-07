/*********************************************************************************************************************
prog_name: clustassist
Purpose: assist in the clustering process
Arguments: filebase electrode_no [-a] [-w] [-j] [-d] [-g]
Notes: only manipulate the clu file, and only when option -w is given
Options: -a : set the artefact cluster to clu_id = 0
         -j : join the clean clusters
         -g : join the cluster with few spikes in autocorrelation but very clear crosscorrelation to another cluster
         -d : delete clu with dirty ref. period and no ref period in cross
         -r : delete clu with few spikes in autocorrelation and dirty
         -w : save the work to the clu file
       
Compile:g++ -Wall -g -o clustassist clustassist.cpp ../../lib/libelectro.a
Author: Kevin Allen
Date:30.05.2009

TO IMPLEMENT:
0) delete the very dirty clusters and all the other clusters that have a common refractoriness with the dirty cluster


***********************************************************************************************************************/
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


using namespace std;
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=2; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  int num_pairs_to_print=20;
  bool with_a_opt=false; // flag
  bool with_w_opt=false; 
  bool with_j_opt=false;
  bool with_k_opt=false;
  bool with_d_opt=false;
  bool with_g_opt=false;
  bool with_r_opt=false;
  bool with_p_opt=false; // print Lratio for all pairs
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "rkawgjdp")) != -1)
    {
      switch (opt)
	{
	case  'a':
	  { // set artefact cluster to id 0
	    with_a_opt=true;
	    break;
	  }
	case  'w':
	  { // to Write the results to the clu file
	    with_w_opt=true;
	    break;
	  }
	case  'j':
	  { // join clusters
	    with_j_opt=true;
	    break;
	  }
	case 'k':
	  { // print the Lratio from K Harris
	    with_k_opt=true;
	    break;
	  }
	case 'd':
	  {
	    with_d_opt=true;
	    break;
	  }
	case 'g':
	  {
	    with_g_opt=true;
	    break;
	  }
	case 'r':
	  {
	    with_r_opt=true;
	    break;
	  }
	case 'p':
	  {
	    with_p_opt=true;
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
      cerr << prog_name
	   << " filebase electrode_no [-a][-j][-w]\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405 4" << '\n';
      cerr <<"Option -a: to remove artefact\n";
      cerr <<"Option -d: delete clu with dirty ref period and no ref in cross\n";
      cerr <<"Option -r: delete clu with few spikes in auto but dirty\n";
      cerr <<"Option -g: join clu with few spikes in auto but beautiful crosscorrelation\n";
      cerr <<"Option -j: try to join clusters\n";
      cerr <<"Option -k: print 20 largest Lratio from Schmitzer-Torberta et al. 2005\n";
      cerr <<"Option -p: print Lratio for all pairs (works with -k option)\n";
      cerr <<"Option -w: will save the results to the clu file\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // for file name
  string filebase = argv[optind];
  string electrode = argv[optind+1];
  string clu_file_name=filebase+".clu."+electrode;
  string res_file_name=filebase+".res."+electrode;
  string fet_file_name=filebase+".fet."+electrode;
  // to store data from file
  int *res;
  int *clu ;
  int **fet; // [columns][row]
  // number of lines or col in files, never change in program
  int clu_lines;
  int res_lines;
  int fet_lines;
  int fet_columns;
  int num_cells; // first line of clu, modified as the program runs
  int res_sampling_rate=20000; // in hz
  /*********************************************
   * read data from res, clu and fet files     *
   ********************************************/
  if(! file_length(prog_name,res_file_name, res_lines))
    {
      return 1;
    }
  res_lines=res_lines;
  res = new int [res_lines];
  if(! read_one_column_file(prog_name, res_file_name, res, res_lines))
    {
      delete[] res;
      return 1;
    }
  if(! file_length(prog_name, clu_file_name, clu_lines))
    {
      return 1;
    }
  if  (res_lines != clu_lines-1)
    {
      cerr << prog_name << ": the size of res and clu files does not match\n"
	   << res_lines << " " <<  clu_lines << '\n';
      delete[] res;
      return 1;
    }
  clu  = new int[clu_lines-1];
  if(! read_clu_file(prog_name, clu_file_name, clu , clu_lines, num_cells))
    {
      delete[] clu ;
      delete[] res;
      return 1;
    }
  if(num_cells == 1)
    {
      cerr << prog_name << ": only "<< num_cells
	   << " cluster in clu file\n"
	   << "nothing to do\n" ;
      delete[] clu ;
      delete[] res;
      return 1;
    }
  if(! file_length(prog_name, fet_file_name, fet_lines))
    {
      return 1;
    }
  if  (fet_lines != clu_lines)
    {
      cerr << prog_name << ": the size of fet and clu files does not match\n"
	   << fet_lines << " " << clu_lines << '\n';
      delete[] clu ;
      delete[] res;
      return 1;
    }
  if (! read_fisrt_value(prog_name, fet_file_name, fet_columns)) // assign fet_columns
    {
      delete[] clu ;
      delete[] res;
      return 1; 
    }
  fet = new int *[fet_columns]; // allocate pointer for column
  for (int i = 0; i < fet_columns; i++)
    {
      fet[i] = new int[fet_lines-1]; // allocat echo column int for all rows
    }
  if(!read_fet_file(prog_name,fet_file_name,fet,fet_lines))
    {
      delete [] *fet;
      delete [] fet; 
      delete [] clu ;
      delete [] res;
      return 1; 
    }
  /**********************************************************
   * call the right function depending on the options       *
   *********************************************************/
  if(with_a_opt== true)
    {
      remove_artefacts(num_cells,
		       res, 
		       clu, 
		       res_lines,
		       res_sampling_rate); 
    }
  if(with_j_opt== true)
    {
      join_clusters_with_clean_auto(num_cells,
				    res, 
				    clu, 
				    res_lines,
				    fet,
				    fet_columns,
				    res_sampling_rate);
    }
  if(with_g_opt== true)
    {
      join_clusters_with_empty_auto_but_good_crosscorrelation(num_cells,
							      clu, 
							      res,
							      res_lines,
							      res_sampling_rate);
    }
  


  if(with_d_opt== true)
    {
      delete_dirty_clusters_without_clean_cross(num_cells,
						clu,
						res,
						res_lines,
						res_sampling_rate);
    }

  if (with_r_opt==true)
    {
      delete_clusters_with_empty_auto_and_noisy(num_cells,
						clu, 
						res,
						res_lines,
						res_sampling_rate);
    }
  if(with_k_opt==true)
    {
      if (with_p_opt==true)
	{num_pairs_to_print=num_possible_pairs(num_cells);}
      else
	{
	  num_pairs_to_print=20;
	}
      run_klustasist(num_cells,
		     num_pairs_to_print,
		     res, 
		     clu, 
		     res_lines,
		     fet,
		     fet_columns);
    }
  if (with_w_opt==true)
	{
	  cout <<"Saving " << clu_file_name << '\n';
	  write_clu_file(prog_name, 
			 clu_file_name,
			 num_cells,
			 clu, 
			 res_lines);
	}
  /// free memory
  delete[] res;
  delete[] clu ;
  for (int i = 0; i < fet_columns; i++)
    { delete [] fet[i]; }
  delete[] fet;
  return 1;
}
