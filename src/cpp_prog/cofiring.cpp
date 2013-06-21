/***********************************************************
Copyright (C) 2010 Kevin Allen
Source file: cofiring.cpp
Purpose: print the number of cofiring events for a list of pairs of cells
Arguments: res_file clu_file pairs window_size [-i <interval_file>][-p][-s]
Compile::g++ -Wall -g -o cofiring cofiring.cpp ../../lib/libelectro.a
Output: cell1 cell2 cofiringevents
***************************************************************/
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
  bool with_a_opt=false;
  bool with_p_opt=false;
  bool with_s_opt=false;
  bool with_f_opt=false;
  bool with_e_opt=false;
  string interval_file_name;
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "i:psafe")) != -1)
    {
      switch (opt)
	{
	case 'i': // intervals
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 'a': // number of anti-cofiring events
	  {
	    with_a_opt=true;
	    break;
	  }
	case 'p': // probability cofiring relative to cell1
	  {
	    with_p_opt=true;
	    break;
	  }
	case 's': // probability cofiring relative to cell1 and cell2
	  {
	    with_s_opt=true;
	    break;
	  }
	case 'f': // cofiring firing rate
	  {
	    with_f_opt=true;
	    break;
	  }
	case 'e': // print all cofiring events
	  {
	    with_e_opt=true;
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
	   << "[-i <fileintervals>] resfile clufile pair_file window_size_in_ms sampling_rate\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu pair_file 100 20000" << '\n';
      cerr << '\n';
      cerr <<"Without s or p option, the program returns the number of cofiring events for each pair.\n";
      cerr <<"Option -i, then give the name of a file containing intervals\n";
      cerr <<"Option -a, print the number of anti-cofiring events\n";
      cerr <<"Option -p, probability that spikes from cell 1 are acompagned with spikes from cell 2\n";
      cerr <<"Option -s, probability that spikes from cell 1 or cell 2 are with a spike from the other cell\n";
      cerr <<"Option -f, print the cofiring rate instead of cofiring count\n";
      cerr <<"Option -e, print all cofiring events of all pairs\n";
      cerr <<"file_pair_list is a list of clu ids with two integer per line, seperated by space\n"
	   <<"file_interval is a list of intervals with one interval per line, two integers seperated by space\n\n";
      cerr << "output: cell1 cell2 num_cofiring\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  string res_file_name = argv[optind];
  string clu_file_name =  argv[optind+1];
  string pair_file_name = argv[optind+2];
  int window_size_res;
  sscanf(argv[optind+3], "%d", &window_size_res); // will be transformed to res 3 lines later
  int res_sampling_rate;
  sscanf(argv[optind+4], "%d", &res_sampling_rate);
  window_size_res=(int)((double)window_size_res*(double)res_sampling_rate/1000); // to go from ms to res value
  int* res;
  int* clu;
  int* cell1;
  int* cell2;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  // to know number of lines in files
  int res_lines = 0;
  int clu_lines = 0;
  int pair_lines = 0;
  int interval_lines = 0;
  int num_cells = 0; // from the clu file first line
  double sec_in_intervals=0;
  
  if (window_size_res<=0)
    {
      cerr << prog_name << ": window_size_res should be larger than 0\n";
      return 1; 
    }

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

 /////////////////////////////////////////////////
 //////////////// read the interval file//////////
 /////////////////////////////////////////////////
 if(with_i_opt==true)
   {
     if(! file_length(prog_name,interval_file_name, interval_lines))
       {
	 delete[] res;
	 delete[] clu;
	 return 1;
       }
     // get the data in the array res_data
     start_interval = new  int[interval_lines];
     end_interval = new int [interval_lines];
     if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
       {
	 delete[] res;
	 delete[] clu;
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
     end_interval[0] = res[res_lines-1] + 1; // get the largest res value and add 1 to analys all spikes
   }
  // make sure the intervals are sorted chronologically
 if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
   {
     delete[] res;
     delete[] clu;
     delete[] start_interval;
     delete[] end_interval;
     return 1;
   }
 // get the index in the res file for the beginning and end of interval
 start_interval_index = new int[interval_lines];
 end_interval_index = new int[interval_lines];
 res_index_for_intervals(prog_name, 
			 interval_lines,
			 start_interval,
			 end_interval, 
			 res_lines, 
			 res,
			 start_interval_index,
			 end_interval_index);
 
  /////////////////////////////////////////////////
 //////////////// read the pair file//////////
 /////////////////////////////////////////////////
 if(! file_length(prog_name,pair_file_name, pair_lines))
   {
     delete[] res;
     delete[] clu;
     delete[] start_interval;
     delete[] end_interval;
     delete[] start_interval_index;
     delete[] end_interval_index;
     return 1;
   }
 // get the data in the array res_data
 cell1 = new int[pair_lines];
 cell2 = new int[pair_lines];
 if(! read_two_columns_file(prog_name, pair_file_name, cell1, cell2, pair_lines))
   {
     delete[] res;
     delete[] clu;
     delete[] start_interval;
     delete[] end_interval;
     delete[] start_interval_index;
     delete[] end_interval_index;
     return 1;
   }

 if(with_f_opt)
   {
     // calculate the total time in seconds in the valid intervals
     sec_in_intervals=0;
     for (int i = 0; i < interval_lines;i++)
       {
	 sec_in_intervals+=(end_interval[i]-start_interval[i])/(double)res_sampling_rate;
       }
   }

 if (with_p_opt==false&&with_s_opt==false&&with_a_opt==false&&with_e_opt==false)  
   {
     if(with_f_opt==false)
       {
	 for (int i = 0; i < pair_lines; i++)
	   {
	     cout << cell1[i] 
		  << " " << cell2[i] << " "  
		  << cofiring(prog_name,
			      cell1[i],
			      cell2[i],
			      res,
			      clu,
			      res_lines,
			      window_size_res,
			      start_interval_index,
			      end_interval_index,
			      interval_lines)
		  << '\n';
	   }
       }
     else
       {	     
	 for (int i = 0; i < pair_lines; i++)
	   {
	     cout << cell1[i] 
		  << " " << cell2[i] << " "  
		  << cofiring(prog_name,
			      cell1[i],
			      cell2[i],
			      res,
			      clu,
			      res_lines,
			      window_size_res,
			      start_interval_index,
			      end_interval_index,
			      interval_lines)/sec_in_intervals
		  << '\n';
	   }
       }
   }
 if (with_a_opt==true)
   {
     if(with_f_opt==false)
       {
	 for (int i = 0; i < pair_lines; i++)
	   {
	     cout << cell1[i] 
		  << " " << cell2[i] << " "  
		  << anti_cofiring(prog_name,
				   cell1[i],
				   cell2[i],
				   res,
				   clu,
				   res_lines,
				   window_size_res,
				   start_interval_index,
				   end_interval_index,
				   interval_lines)
		  << '\n';
	   }
       }
     else
       {
	 for (int i = 0; i < pair_lines; i++)
	   {
	     cout << cell1[i] 
		  << " " << cell2[i] << " "  
		  << anti_cofiring(prog_name,
				   cell1[i],
				   cell2[i],
				   res,
				   clu,
				   res_lines,
				   window_size_res,
				   start_interval_index,
				   end_interval_index,
				   interval_lines)/sec_in_intervals
		  << '\n';
	   }
       }
   }
 if (with_p_opt==true)
   {
     for (int i = 0; i < pair_lines; i++)
       {
	 cout << cell1[i] 
	      << " " << cell2[i] << " "  
	      << cofiring_probability(prog_name,
				      cell1[i],
				      cell2[i],
				      res,
				      clu,
				      res_lines,
				      window_size_res,
				      start_interval_index,
				      end_interval_index,
				      interval_lines)
	      << '\n';
       }
   }
 if (with_s_opt==true)
   {
     for (int i = 0; i < pair_lines; i++)
       {
	 cout << cell1[i] 
	      << " " << cell2[i] << " "  
	      << cofiring_probability_both_cells(prog_name,
						 cell1[i],
						 cell2[i],
						 res,
						 clu,
						 res_lines,
						 window_size_res,
						 start_interval_index,
						 end_interval_index,
						 interval_lines)
	      << '\n';
       }
   }
 if(with_e_opt)
   {
     for (int i = 0; i < pair_lines; i++)
       {
	 // time output is in ms. And it is relative to the time in the intervals
	 // not to the res value
	 print_cofiring_events(prog_name,
			       cell1[i],
			       cell2[i],
			       res,
			       clu,
			       res_lines,
			       window_size_res,
			       start_interval,
			       end_interval,
			       start_interval_index,
			       end_interval_index,
			       interval_lines,
			       res_sampling_rate);
       }
   }
 
 

 ////////////////// free memory /////////////////////////////
 delete[] res;
 delete[] clu;
 delete[] start_interval;
 delete[] end_interval;
 delete[] start_interval_index;
 delete[] end_interval_index;
 delete[] cell1;
 delete[] cell2;
 return 0;
}
