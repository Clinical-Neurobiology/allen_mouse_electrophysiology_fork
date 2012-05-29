/**************************************************************
instantaneous_firing_rate_relationship.cpp
Purpose: calculate the relationship between the mean firing rate of a group of pyramidal cells with that of an interneuron
Arguments: res clu window_ms sampling_rate clu cell_list [-i <intervals>] 
Author:Kevin Allen
Date:02.02.2012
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
  int num_arg_needed=6; // required, excluding prog name
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  bool with_i_opt=false; // flag
  bool with_r_opt=false;
  bool with_m_opt=false;
  double min_mean_firing_rate=0;
  double max_mean_firing_rate=5;
  double interval_mean_firing_rate=1;
  string interval_file_name;
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "i:rmn:")) != -1)
    {
      switch (opt)
	{
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
 	  }
	case 'r':
	  {
	    with_r_opt=true;
	    break;
 	  }
	case 'm':
	  {
	    with_m_opt=true;
	    break;
 	  }
	case 'n':
	  {
	    interval_mean_firing_rate=atof(optarg);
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
	   << " res clu window_ms sampling_rate clu cell_list [-i <intervals>] \n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu 100 20000 2 cell_list" << '\n';
      cerr << '\n';
      cerr <<"option -i, then give the name of a file containing intervals\n";
      cerr << "option -r, print the r value between mean firing rate of cell list and the cluster of interest\n";
      cerr << "option -m, print the mean firing rate of the cluster of interest at different mean firing rates\n";
      cerr << "option -n, change the interval for the mean firing rate of interneurons\n";
      cerr <<"interval_file is a list of intervals with one interval per line, two integers seperated by space\n\n";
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
  int window_size_ms, window_size_res;
  int res_sampling_rate;
  sscanf(argv[optind+2], "%d", &window_size_ms);
  sscanf(argv[optind+3], "%d", &res_sampling_rate);
  int clu_one[1];
  sscanf(argv[optind+4], "%d", clu_one);
  string cells_file_name = argv[optind+5];
  window_size_res=window_size_ms*res_sampling_rate/1000;


  
  // to get data form the files
  int* res;
  int* clu;
  int* cells;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
 
  // to know number of lines in files
  int res_lines = 0;
  int clu_lines = 0;
  int interval_lines = 0;
  int cells_lines=0;
  int num_cells;// from clu file
  double* instantaneous_fr_clu_one;
  double* instantaneous_fr_list;
  double* instantaneous_fr_list_mean;
  int number_windows;
  int number_valid_windows;

  double correlation_coefficient;
  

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
 ///////////////////////////////////////////////////
 //////////////// read the clu file//////////
 /////////////////////////////////////////////////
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
 ////// read the cell list file
 ////////////////////////////////////////////////////////////
 if(! file_length(prog_name,cells_file_name, cells_lines))
   {
     delete[] res;
     delete[] clu;
     return 1;
   }
 cells = new int[cells_lines];
 if(! read_one_column_file(prog_name,cells_file_name, cells, cells_lines))
   {
     delete[] res;
     delete[] clu;
     delete[] cells;
     return 1;
   }

 
 // ///////////////////////////////////////////////////////////
 // //////////////// read the interval file//////////
 // ///////////////////////////////////////////////////////////
 if(with_i_opt==true)
   {
     if(! file_length(prog_name,interval_file_name, interval_lines))
       {
 	 delete[] res;
 	 delete[] clu;
 	 delete[] cells;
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
      delete[] cells;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 0;
     }

 instantaneous_fr_clu_one= new double [number_windows]; 
 instantaneous_fr_list=new double [number_windows*cells_lines];
 instantaneous_fr_list_mean=new double [number_windows];
 set_array_to_value(instantaneous_fr_clu_one,number_windows,0.0);
 set_array_to_value(instantaneous_fr_list, number_windows*cells_lines,0.0);
 set_array_to_value(instantaneous_fr_list_mean, number_windows,0.0);





 // get the firing rate of all the cells in the window
 number_spikes_per_cell_in_windows(prog_name,
 				   res,
 				   clu,
 				   res_lines,
 				   window_size_res,
 				   cells,
 				   cells_lines,
 				   instantaneous_fr_list,
 				   number_windows*cells_lines,
 				   start_interval_index,
 				   end_interval_index,
 				   interval_lines,
 				   number_valid_windows);
 
 // convert from spike to rate
 for (int i = 0; i < number_windows*cells_lines; i++)
   {
     instantaneous_fr_list[i]=instantaneous_fr_list[i]/((double)window_size_ms/1000);
   }

 // get the firing rate of the cell of interest
 number_spikes_per_cell_in_windows(prog_name,
 				   res,
 				   clu,
 				   res_lines,
 				   window_size_res,
 				   clu_one,
 				   1,
 				   instantaneous_fr_clu_one,
 				   number_windows,
 				   start_interval_index,
 				   end_interval_index,
 				   interval_lines,
 				   number_valid_windows);

 // convert from spike to rate
 for (int i = 0; i < number_windows; i++)
   {
     instantaneous_fr_clu_one[i]=instantaneous_fr_clu_one[i]/((double)window_size_ms/1000);
   }
 
 // get the mean fr of the cell list at each window
 for(int i = 0 ; i < number_windows; i++)
   {
     for (int j = 0; j < cells_lines; j++) 
       {
 	 instantaneous_fr_list_mean[i]+=instantaneous_fr_list[(number_windows*j)+i];
       }
     instantaneous_fr_list_mean[i]= instantaneous_fr_list_mean[i]/cells_lines;
   }
 
 if(with_r_opt)
   {
     correlation_coefficient=correlation(prog_name, instantaneous_fr_list_mean,instantaneous_fr_clu_one,number_valid_windows, -1);
     cout << clu_one[0] << " " << correlation_coefficient << '\n';
   }
 
 if(with_m_opt)
   {
     double end_int;
     int n;
     double* fr;
     fr = new double [number_valid_windows];
     for (double rate=min_mean_firing_rate; rate<max_mean_firing_rate; rate=rate+interval_mean_firing_rate) 
       {
	 end_int=rate+interval_mean_firing_rate;
	 n=0;
	 for(int i = 0; i < number_valid_windows;i++)
	   {
	     if((instantaneous_fr_list_mean[i]>rate) && instantaneous_fr_list_mean[i]<=end_int)
	       {
		 fr[n]=instantaneous_fr_clu_one[i];
		 n++;
	       }
	   } 
	 cout << clu_one[0] << " " << rate+interval_mean_firing_rate/2 << " " << mean(n,fr,-1.0) << " " << standard_error(n,fr,-1.0) << " " <<   n << '\n';
       }
     delete[] fr;
   }



 /////  free memory /////////////////////////////
 delete[] cells;
 delete[] instantaneous_fr_clu_one;
 delete[] instantaneous_fr_list;
 delete[] instantaneous_fr_list_mean;
 delete[] res;
 delete[] clu;
 delete[] start_interval;
 delete[] end_interval;
 delete[] start_interval_index;
 delete[] end_interval_index;
 return 0;
}
