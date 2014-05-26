/**************************************************************
instantaneous_firing_rate_kernel.cpp
Purpose: calculate instantaneous firing rate using local spike density
generated with a gaussian kernel
Arguments: res clu window_ms sampling_rate kernel_sd_ms [-c <list_cells>] [-i <intervals>] 
Author:Kevin Allen
Date:28.06.2013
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
  bool with_c_opt=false;
  bool with_s_opt=false;
  bool with_d_opt=false;
  string interval_file_name;
  string cell_file_name;
  double smooth=0;
  double max_rate_distribution=100;
  double min_rate_distribution=0;
  int num_bins_distribution=10;
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "c:i:s:dm:M:b:")) != -1)
    {
      switch (opt)
	{
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
 	  }
	case 'c':
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
	    break;
 	  }

	case 's':
	  {
	    with_s_opt=true;
	    smooth=atof(optarg);
	    break;
 	  }
	case 'd':
	  {
	    with_d_opt=true;
	    break;
 	  }
	case 'm':
	  {
	    min_rate_distribution=atof(optarg);
	    break;
 	  }
	case 'M':
	  {
	    max_rate_distribution=atof(optarg);
	    break;
 	  }
	case 'b':
	  {
	    num_bins_distribution=atoi(optarg);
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
	   << " res clu kernel_sd_ms bin_size_ms sampling_rate [-i <intervals>] [-c <cells>]\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu 50 50 20000" << '\n';
      cerr << '\n';
      cerr <<"option -i, then give the name of a file containing intervals\n";
      cerr <<"option -c, then give the name of a file containing clu id\n";
      cerr <<"option -s, smooth the instantaneous firing rate\n";
      cerr <<"option -d, print the density distribution of instantaneous firing rate\n";
      cerr <<"option -m, set minimum rate in density distribution of instantaneous firing rate\n";
      cerr <<"option -M, set maximum rate in density distribution of instantaneous firing rate\n";
      cerr <<"option -b, set the number of bins in the density distribution of instantaneous firing rate\n";
      cerr <<"file_interval is a list of intervals with one interval per line, two integers seperated by space\n\n";
      cerr << "output: cell1 time_window_ms instantaneous_firing_rate\n\n";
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
  double kernel_sd_ms, kernel_sd_res;
  int bin_size_ms;
  int bin_size_res;
  int res_sampling_rate;

  sscanf(argv[optind+2], "%lf", &kernel_sd_ms);
  sscanf(argv[optind+3], "%d", &bin_size_ms);
  sscanf(argv[optind+4], "%d", &res_sampling_rate);
  kernel_sd_res=kernel_sd_ms*res_sampling_rate/1000;
  bin_size_res=bin_size_ms*res_sampling_rate/1000;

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
  int cell_lines = 0;
  int interval_lines = 0;
  int num_cells;// from clu file
  double* instantaneous_fr=NULL;
  int* res_time_per_bin=NULL;
  
  int number_windows;
  int number_valid_bins;
  int firing_rate_in_windows_lines=0;

  double* ptrd=NULL;
  int* ptri=NULL;
  
  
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
 ////// read the cell file                //////////
 ////////////////////////////////////////////////////////////

 if(with_c_opt)
   {
     if(! file_length(prog_name,cell_file_name, cell_lines))
       {
	 delete[] res;
	 delete[] clu;
	 return 1;
       }
     cells = new int[cell_lines];
     if(! read_one_column_file(prog_name,cell_file_name, cells, cell_lines))
       {
	 delete[] res;
	 delete[] clu;
	 delete[] cells;
	 return 1;
       }
   }
 else
   {
     cell_lines = num_cells;
     cells = new int[cell_lines];
     for (int i = 0; i < num_cells; i++)
       {
	 cells[i]=i+1; // from 1 to num_cells
       }
   }
 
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
                                                  
 number_windows=(find_max(res_lines,res)/bin_size_res);
 if(find_max(res_lines,res)%bin_size_res!=0)
   {number_windows++;}
 if (number_windows <1)
   {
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
 res_time_per_bin= new int [number_windows*cell_lines]; // cells x windows
 

 firing_rate_per_cells_time_windows(prog_name,
				    res,clu,res_lines, 
				    bin_size_res,
				    kernel_sd_res,
				    cells, cell_lines,
				    instantaneous_fr, res_time_per_bin, 
				    number_windows*cell_lines,
				    number_valid_bins,
				    start_interval,
				    end_interval,
				    start_interval_index,
				    end_interval_index,
				    interval_lines,
				    res_sampling_rate);

 for (int i = 0; i < cell_lines; i++)
   {
     ptrd=instantaneous_fr+(i*number_windows);
     ptri=res_time_per_bin+(i*number_windows);
     for(int j =0; j < number_valid_bins; j++)
       {
	 cout << cells[i] << " " << ptri[j] << " " <<  ptrd[j] << '\n';
       }
   }












 // if(with_S_opt==false)
 //   {// change from spike count to Hz
 //     double to_hz=1000.0/window_size_ms;
 //     cerr << to_hz << '\n';
 //     for (int i = 0; i < cell_lines; i++)
 //       {
 // 	 ptrd=instantaneous_fr+ (i*number_windows);
 // 	 for(int j =0; j < number_valid_windows; j++)
 // 	   {
 // 	     ptrd[j]=ptrd[j]*to_hz;
 // 	   }
 //       }
 //   }

 // if(with_s_opt)
 //   {
 //     for (int i = 0; i < cell_lines; i++)
 //       {
 // 	 ptrd=instantaneous_fr+ (i*number_windows);
 // 	 smooth_double_gaussian(prog_name,ptrd, number_valid_windows,smooth, -999);
 //       }
 //   }
 // if(with_d_opt==false)
 //   {
 //     for (int i = 0; i < cell_lines; i++)
 //       {
 // 	 ptrd=instantaneous_fr+ (i*number_windows);
 // 	 ptri=res_time_per_bin+(i*number_windows);
 // 	 for(int j =0; j < number_valid_windows; j++)
 // 	   {
 // 	     cout << cells[i] << " " << (double)ptri[j]/(double)res_sampling_rate << " " <<  ptrd[j] << '\n';
 // 	   }
 //       }
 //   }
 // if(with_d_opt)
 //   { //  calculate the density distribution of firing rate for each cell
 //     d_distribution=new double [num_bins_distribution];
 //     double interval=(max_rate_distribution-min_rate_distribution)/num_bins_distribution;
 //     for (int i = 0; i < cell_lines; i++)
 //       {
 // 	 ptrd=instantaneous_fr+ (i*number_windows);
 // 	 density_distribution(prog_name,
 // 			      ptrd,number_valid_windows,
 // 			      d_distribution,num_bins_distribution,
 // 			      min_rate_distribution,max_rate_distribution);
 // 	 for(int j=0; j<num_bins_distribution;j++)
 // 	   {
 // 	     cout << cells[i] << " " << min_rate_distribution+(interval*j) << " " << d_distribution[j] << '\n';
 // 	   }
 //       }
 //     delete[] d_distribution;
 //   }


 ////////////////// free memory /////////////////////////////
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
