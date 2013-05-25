/**************************************************************
instantaneous_firing_correlation.cpp
Purpose: print the correlation coefficient between instantaneous firing rate of pairs of cells
Arguments: res clu window_ms sampling_rate [-c <list_cells>] [-i <intervals>] 
Compile:g++ -Wall -g -o firing_rate firing_rate.cpp ../../lib/libelectro.a
std::cout  cell_id firing_rate
Author:Kevin Allen
Date:27.12.2008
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
  // parce the arguments from the command line
  int num_arg_needed=5; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  bool with_i_opt=false; // flag
  bool with_s_opt=false;
  bool with_S_opt=false;
  string interval_file_name;
  int num_shufflings=100;
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "i:sS:")) != -1)
    {
      switch (opt)
	{
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
 	  }
	case 's':
	  {
	    with_s_opt=true;
	    break;
 	  }
	case 'S':
	  {
	    with_S_opt=true;
	    num_shufflings=atoi(optarg);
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
	   << " res clu pairs window_ms sampling_rate [-i <intervals>] \n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu pairs 100 20000" << '\n';
      cerr << '\n';
      cerr <<"option -i, then give the name of a file containing intervals\n";
      cerr <<"option -s, then output the number of spikes considered in correlation for each cell\n";
      cerr <<"option -S, output r value after shuffling the instantaneous firing rate windows\n";
      cerr <<"pair_file is a file with 2 id seperated by a space\n"
	   <<"file_interval is a list of intervals with one interval per line, two integers seperated by space\n\n";
      cerr << "output: cell1_cell2 correlation_coefficient\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }
  // get the required, non-option arguments
  string res_file_name = argv[optind];
  string clu_file_name =  argv[optind+1];
  string pair_file_name = argv[optind+2];
  int window_size_ms, window_size_res;
  int res_sampling_rate;
  sscanf(argv[optind+3], "%d", &window_size_ms);
  sscanf(argv[optind+4], "%d", &res_sampling_rate);
  window_size_res=window_size_ms*res_sampling_rate/1000;
  
  // to get data form the files
  int* res;
  int* clu;
  int* clu1;
  int* clu2;
  int* cells;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  // to know number of lines in files
  int res_lines = 0;
  int clu_lines = 0;
  int pair_lines = 0;
  int interval_lines = 0;
  int cell_lines;
  int num_cells;// from clu file
  double* instantaneous_fr=NULL;
  double* instantaneous_1=NULL;
  double* instantaneous_2=NULL;
  double correlation_coefficient;
  int number_windows;
  int number_valid_windows;
  
  /////////////////////////////////////////////
  //////////////// read the res file//////////
  /////////////////////////////////////////////
  if(! file_length(prog_name,res_file_name, res_lines))
    {
      return 1;
    }
  res = new int [res_lines];
 if(! read_one_column_file(prog_name, res_file_name, res, res_lines))
   {
     delete[] res;
     return 1;
   }
 ////////////////////////////////////////////
 //////////////// read the clu file//////////
 ////////////////////////////////////////////
 if(! file_length(prog_name, clu_file_name, clu_lines))
   {
     delete[] res;
     return 1;
   }
 
 clu = new int[clu_lines-1];
 if(! read_clu_file(prog_name, clu_file_name, clu, clu_lines, num_cells))
   {
     delete[] res;
     delete[] clu;
     return 1;
   }
 ////////////////  check for length of clu and res files ///////////////
 if (res_lines != clu_lines -1)
   {
     cerr <<prog_name <<": problem with the length of " 
	  << res_file_name << " and " << clu_file_name <<'\n';
     delete[] res;
     delete[] clu;
     return 1;
   }
 ////////////////////////////////////////////////////////////
 ////// read the pair file                //////////
 ////////////////////////////////////////////////////////////
 if(! file_length(prog_name,pair_file_name, pair_lines))
   {
     delete[] res;
     delete[] clu;
     return 1;
   }
 clu1 = new int[pair_lines];
 clu2 = new int[pair_lines];
 if(! read_two_columns_file(prog_name,pair_file_name, clu1,clu2, pair_lines))
   {
     delete[] res;
     delete[] clu;
     delete[] clu1;
     delete[] clu2;
     return 1;
   }
 ///// make a list of cells that includes all the cells that are in the pairs ///
 cell_lines = num_cells_in_pairs(pair_lines,clu1,clu2);
 cells = new int [cell_lines];
 cell_list_from_pairs(pair_lines,clu1,clu2,cells);

 /////////////////////////////////////////////////
 //////////////// read the interval file//////////
 /////////////////////////////////////////////////
 if(with_i_opt==true)
   {
     if(! file_length(prog_name,interval_file_name, interval_lines))
       {
	 delete[] res;
	 delete[] clu;
	 delete[] cells;
	 delete[] clu1;
	 delete[] clu2;
	 return 1;
       }
     // get the data in the array res_data
     start_interval = new  int[interval_lines];
     end_interval = new int [interval_lines];
     if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
       {
	 delete[] res;
	 delete[] clu;
	 delete[] cells;
	 delete[] clu1;
	 delete[] clu2;
	 delete[] start_interval;
	 delete[] end_interval;
	 return 1;
       }
   }
 else // if the option interval was not given, make an interval covering all session
   {
     interval_lines=1;
     start_interval = new  int[interval_lines];
     end_interval = new int [interval_lines];
     start_interval[0]= 0;
     end_interval[0] = res[res_lines-1] + 1; // get the largest res value + 1
   }
 // make sure the intervals are sorted chronologically
 if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
   {
     delete[] res;
     delete[] clu;
     delete[] cells;
     delete[] clu1;
     delete[] clu2;
     delete[] start_interval;
     delete[] end_interval;
     return 1;
   }
 // get the index in the res file for the beginning and end of interval
 start_interval_index = new int[interval_lines];
 end_interval_index = new int[interval_lines];
 if(! res_index_for_intervals(prog_name, 
			      interval_lines,
			      start_interval,
			      end_interval, 
			      res_lines, 
			      res,
			      start_interval_index,
			      end_interval_index))
   {
     delete[] res;
     delete[] clu;
     delete[] cells;
     delete[] clu1;
     delete[] clu2;
     delete[] start_interval;
     delete[] end_interval;
     delete[] start_interval_index;
     delete[] end_interval_index;
     return 1;
   }
 
 number_windows=(find_max(res_lines,res)/window_size_res);
 if(find_max(res_lines,res)%window_size_res!=0)
   {number_windows++;}
 if (number_windows <1)
    {
       delete[] clu1;
       delete[] clu2;
       delete[] cells;
       delete[] res;
       delete[] clu;
       delete[] cells;
       delete[] start_interval;
       delete[] end_interval;
       delete[] start_interval_index;
       delete[] end_interval_index;
       return 0;
     }

 instantaneous_fr= new double [number_windows*cell_lines]; // cells x windows
 set_array_to_value (instantaneous_fr, number_windows*cell_lines,0.0);
 
 number_spikes_per_cell_in_windows(prog_name,
				   res,
				   clu,
				   res_lines,
				   window_size_res,
				   cells,
				   cell_lines,
				   instantaneous_fr,
				   number_windows*cell_lines,
				   start_interval_index,
				   end_interval_index,
				   interval_lines,
				   number_valid_windows);
 
 
 // cerr << "number valid windows: " << number_valid_windows << '\n';
 
 if(with_s_opt==false&&with_S_opt==false)
   { // print the correlation between ifr
     for (int i = 0 ; i < pair_lines; i++)
       {
	 // get the address of pointer to instantaneous_fr
	 for (int j = 0; j < cell_lines; j++)
	   {
	     if (cells[j]==clu1[i])
	       {
		 instantaneous_1=instantaneous_fr + (j*number_windows);
	       }
	     if (cells[j]==clu2[i])
	       {
		 instantaneous_2=instantaneous_fr + (j*number_windows);
	       }
	   }
	 correlation_coefficient=correlation (prog_name, instantaneous_1,instantaneous_2, number_valid_windows, -1);
	 cout << clu1[i] << " " << clu2[i] << " " << correlation_coefficient << '\n';
       }
   }
 if(with_s_opt)
   { // print the number of spikes considered in the correlation
     for (int i = 0 ; i < pair_lines; i++)
       {
	 // get the address of pointer to instantaneous_fr
	 for (int j = 0; j < cell_lines; j++)
	   {
	     if (cells[j]==clu1[i])
	       {
		 instantaneous_1=instantaneous_fr + (j*number_windows);
	       }
	     if (cells[j]==clu2[i])
	       {
		 instantaneous_2=instantaneous_fr + (j*number_windows);
	       }
	   }
	 cout << clu1[i] << " " << clu2[i] << " " << sum(number_valid_windows,instantaneous_1) << " " << sum(number_valid_windows,instantaneous_2) << '\n';
       }
   }
 if(with_S_opt)
   { // print the r value after shifting the instantaneous firing rate values by a 
     // random amount for each cell individually
     unsigned int iseed = (unsigned int)time(NULL);
     srand(iseed);
     double* shu_fr_1= new double[number_valid_windows];
     double* shu_fr_2= new double[number_valid_windows];
     for(int i = 0; i < num_shufflings; i++)
       {
	 for (int i = 0 ; i < pair_lines; i++)
	   {
	     // get the address of pointer to instantaneous_fr
	     for (int j = 0; j < cell_lines; j++)
	       {
		 if (cells[j]==clu1[i])
		   {
		     instantaneous_1=instantaneous_fr + (j*number_windows);
		   }
		 if (cells[j]==clu2[i])
		   {
		     instantaneous_2=instantaneous_fr + (j*number_windows);
		   }
	       }
	     
	     shift_vector_circular_boundry_conditions(instantaneous_1,number_valid_windows,shu_fr_1);
	     shift_vector_circular_boundry_conditions(instantaneous_2,number_valid_windows,shu_fr_2);
	     correlation_coefficient=correlation (prog_name, shu_fr_1,shu_fr_2, number_valid_windows, -1);
	     cout << clu1[i] << " " << clu2[i] << " " << correlation_coefficient << '\n';
	   }
       }
     delete[] shu_fr_1;
     delete[] shu_fr_2;
   }
 




  ////////////////// free memory /////////////////////////////
  delete[] clu1;
  delete[] clu2;
  delete[] cells;
  delete[] instantaneous_fr;
  delete[] res;
  delete[] clu;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
  return 0;
}
