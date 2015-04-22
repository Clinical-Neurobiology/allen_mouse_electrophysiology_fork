/**************************************************************
Copyright (C) 2015 Kevin Allen
Source file: res_clu_spike_selection.cpp
Purpose: select spikes that are or not part of a burst, subsample to the lowest number
std::cout clu res
Author:Kevin Allen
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



struct spk{
  int res;
  int clu;
  int burst;
  int rand;
};

// function to sort hiRate_event based on peak_res with qsort
static int cmp_spk_rand(const void *p1, const void *p2)
{
  int y1 = ((const struct spk*)p1)->rand;
  int y2 = ((const struct spk*)p2)->rand;
  if (y1 < y2)
    return -1;
  if (y1 >= y2)
    return 1;
  return 0;
}

// function to sort hiRate_event based on peak_res with qsort
static int cmp_spk_res(const void *p1, const void *p2)
{
  int y1 = ((const struct spk*)p1)->res;
  int y2 = ((const struct spk*)p2)->res;
  if (y1 < y2)
    return -1;
  if (y1 > y2)
    return 1;
  return 0;
}





/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=5; // required
  int non_opt_arguments; // given by the user
  char *prog_name=argv[0];
  bool with_c_opt=false; // flag
  string cell_file_name;
  int opt; // to get the option
  srand(time(NULL));
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "c:")) != -1)
    {
      switch (opt)
	{
	case  'c': // cell list
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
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
	   << " [-c <file_cell_list>] resfile clufile sampling_rate max_burst_ms min_isolated_spike_ms\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu 20000 10 200" << '\n';
      cerr << '\n';
      cerr <<"Option -c, then give the name of a file containing a list of cells\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n";
      cerr << "output: clu res\n\n";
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
  int sampling_rate;
  sscanf(argv[optind+2], "%d", &sampling_rate);

  double max_burst_ms;
  double min_isolated_spike_ms;
  int max_burst_res;
  int min_isolated_spike_res; 
  sscanf(argv[optind+3], "%lf", &max_burst_ms);
  sscanf(argv[optind+4], "%lf", &min_isolated_spike_ms);
  max_burst_res=(int)(max_burst_ms*(double)sampling_rate)/1000;
  min_isolated_spike_res=(int)(min_isolated_spike_ms*(double)sampling_rate)/1000;


   // to get data form the files
  int* res;
  int* clu;
  int* cells; // store the clu no for pairs
  int* burst_res;
  int* burst_clu;
  int burst_lines;
  // to know number of lines in files
  int res_lines = 0;
  int clu_lines = 0;
  int cell_lines = 0;
  int num_cells = 0; // from the clu file first line

  int* burst;
  
  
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
 //////////////// read the cell list file if needed//////////
 ////////////////////////////////////////////////////////////
  if (with_c_opt==true)
    {
      if(! file_length(prog_name,cell_file_name,cell_lines))
	{
	  delete[] res;
	  delete[] clu;
	  return 1;
	}
      cells = new  int[cell_lines];
      if(! read_one_column_file(prog_name,cell_file_name, cells, cell_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  return 1;
	}
    }
  else // if the option cell list was not given, just create a list of all the cells in clu file
    {
      cell_lines = num_cells;
      cells = new int[cell_lines];
      for (int i = 0; i < num_cells; i++)
	{
	  cells[i]=i+1; // from 1 to num_cells
	}
    }

  ///////////////////////////////////////////
  /// allocate the memory for burst info  ///
  /// 0 not selected, 1 burst, 2 isolated ///
  ///////////////////////////////////////////
  burst = new int [res_lines];
  for(int i=0; i<res_lines; i++)
    burst[i]=0; 
  
  

  ///////////////////////////////////////////////////////
  ///// identify the spikes that are part of a burst ////
  ///////////////////////////////////////////////////////
  burst_res = new int [res_lines];
  burst_clu = new int [res_lines];
  //  identify_burst_spikes(clu,res,burst,res_lines,max_burst_res); // set burst to 1
  identify_spike_bursts(cells,cell_lines,clu,res,res_lines,max_burst_res,burst_res,burst_clu,burst_lines);// group spikes of a burst into a single burst

  /////////////////////////////////////
  ////// identify isolated spikes  ////
  /////////////////////////////////////
  identify_isolated_spikes(clu,res,burst,res_lines,min_isolated_spike_res); // set isolated to 2


  ///////////////////////////////////////////////////////////////////////////////
  ///// subsample each cells so that n for bursty and isolated is the same   ////
  ///////////////////////////////////////////////////////////////////////////////
  spk* spike_one_cell;
  spk* spike_all;
  spike_one_cell = new spk[res_lines];
  spike_all = new spk[res_lines];
  int spike_all_lines=0;

  // count how many isolated and bursts for this cell
  int sumb,sumi,selected_spikes;
  for (int i = 0; i < cell_lines; i++)
    {
      // get the number of isolated spikes
      sumi=0;
      for(int j = 0; j < res_lines; j++)
	{
	  if(clu[j]==cells[i])
	    {
	      if(burst[j]==2)
		sumi++;
	    }
	}
      // get the number of bursts
      sumb=0;
      for(int j = 0; j < burst_lines;j++)
	{
	  if(burst_clu[j]==cells[i])
	    {
	      sumb++;
	    }
	}

      if(sumb<sumi) // subsample isolated spikes
	{
	  // copy the isolated spikes in spike_one_cell
	  // and assigned a random number
	  selected_spikes=0;
	  for(int j = 0; j < res_lines; j++)
	    {
	      if(clu[j]==cells[i])
		{
		  if(burst[j]==2)
		    {
		      spike_one_cell[selected_spikes].res=res[j];
		      spike_one_cell[selected_spikes].clu=clu[j];
		      spike_one_cell[selected_spikes].burst=burst[j];
		      spike_one_cell[selected_spikes].rand=rand();
		      selected_spikes++;
		    }
		}
	    }

	  // cerr << "before sorting\n";
	  // for(int j = 0; j < selected_spikes; j++)
	  //   {
	  //     cout << spike_one_cell[j].res << " " 
	  // 	   << spike_one_cell[j].clu << " " 
	  // 	   << spike_one_cell[j].burst << " " 
	  // 	   << spike_one_cell[j].rand << "\n";
	  //   }

	  //sort the spike_one_cell according to rand
	  qsort(spike_one_cell, selected_spikes, sizeof(spike_one_cell[0]), cmp_spk_rand);
	  
	  // cerr << "after sorting\n";
	  // for(int j = 0; j < selected_spikes; j++)
	  //   {
	  //     cout << spike_one_cell[j].res << " " 
	  // 	   << spike_one_cell[j].clu << " " 
	  // 	   << spike_one_cell[j].burst << " " 
	  // 	   << spike_one_cell[j].rand << "\n";
	  //   }
	  selected_spikes=sumb;
	  // copy the burst spikes after the selected isolated spikes
	  for(int j = 0; j < burst_lines; j++)
	    {
	      if(burst_clu[j]==cells[i])
		{
		  spike_one_cell[selected_spikes].res=burst_res[j];
		  spike_one_cell[selected_spikes].clu=burst_clu[j];
		  spike_one_cell[selected_spikes].burst=1;
		  spike_one_cell[selected_spikes].rand=rand();
		  selected_spikes++;
		}
	    }
	} 
      else // subsample burst spikes
	{
	  //cerr << "cell " << cells[i] << ": subsample burst spikes\n" ;
	  // copy the burst in spike_one_cell
	  // and assigned a random number
	  selected_spikes=0;
	  for(int j = 0; j < burst_lines; j++)
	    {
	      if(burst_clu[j]==cells[i])
		{
		  spike_one_cell[selected_spikes].res=burst_res[j];
		  spike_one_cell[selected_spikes].clu=burst_clu[j];
		  spike_one_cell[selected_spikes].burst=1;
		  spike_one_cell[selected_spikes].rand=rand();
		  selected_spikes++;
		}
	    }
	  // cerr << "before sorting\n";
	  // for(int j = 0; j < selected_spikes; j++)
	  //   {
	  //     cout << spike_one_cell[j].res << " " 
	  // 	   << spike_one_cell[j].clu << " " 
	  // 	   << spike_one_cell[j].burst << " " 
	  // 	   << spike_one_cell[j].rand << "\n";
	  //   }
	  //sort the spike_one_cell according to rand
	  qsort(spike_one_cell, selected_spikes, sizeof(spike_one_cell[0]), cmp_spk_rand);
	  // cerr << "after sorting\n";
	  // for(int j = 0; j < selected_spikes; j++)
	  //   {
	  //     cout << spike_one_cell[j].res << " " 
	  // 	   << spike_one_cell[j].clu << " " 
	  // 	   << spike_one_cell[j].burst << " " 
	  // 	   << spike_one_cell[j].rand << "\n";
	  //   }
	  selected_spikes=sumi;
	  // copy the isolated spikes after the selected isolated spikes
	  for(int j = 0; j < res_lines; j++)
	    {
	      if(clu[j]==cells[i])
		{
		  if(burst[j]==2)
		    {
		      spike_one_cell[selected_spikes].res=res[j];
		      spike_one_cell[selected_spikes].clu=clu[j];
		      spike_one_cell[selected_spikes].burst=burst[j];
		      spike_one_cell[selected_spikes].rand=rand();
		      selected_spikes++;
		    }
		}
	    }
	}

      // copy the selected spikes of this cell into the spike_all
      for(int j = 0; j < selected_spikes; j++)
	{
	  spike_all[spike_all_lines].res=spike_one_cell[j].res;
	  spike_all[spike_all_lines].clu=spike_one_cell[j].clu;
	  spike_all[spike_all_lines].burst=spike_one_cell[j].burst;
	  spike_all_lines++;
	}

      // cout << "cell selection\n";
      // for(int j = 0; j < selected_spikes; j++)
      // 	{
      // 	  cout << spike_one_cell[j].res << " " 
      // 	       << spike_one_cell[j].clu << " " 
      // 	       << spike_one_cell[j].burst << " " 
      // 	       << spike_one_cell[j].rand << "\n";
      // 	}

      // cerr << cells[i] << " " 
      // 	   << sumb << " " 
      // 	   << sumi << " "
      // 	   << selected_spikes << "\n" ;
    }

  // sort spike_all according to res values
  qsort(spike_all, spike_all_lines, sizeof(spike_all[0]), cmp_spk_res);


  for(int i = 0; i < spike_all_lines; i++)
    {
      cout << spike_all[i].res << " " 
	   << spike_all[i].clu << " " 
	   << spike_all[i].burst << "\n" ;
    }
  
  ////////////////// free memory /////////////////////////////
  delete[] res;
  delete[] clu;
  delete[] cells;
  delete[] burst;
  delete[] spike_one_cell;
  delete[] spike_all;
  return 0;
}
