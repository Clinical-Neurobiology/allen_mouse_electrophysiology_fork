/*****************************************************************
Functions to work with intervals
******************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <ctime> 
#include <math.h>
#include "libelectro.h"
using namespace std;

// // function to sort spikes based on random numbers with qsort
// static int cmp_spike_rand(const void *p1, const void *p2)
// {
//   int y1 = ((const struct spike*)p1)->rand;
//   int y2 = ((const struct spike*)p2)->rand;
//   if (y1 < y2)
//     return -1;
//   if (y1 > y2)
//     return 1;
//   return 0;
// }
// // function to sort spikes based on random numbers with qsort
// static int cmp_spike_res(const void *p1, const void *p2)
// {
//   int y1 = ((const struct spike*)p1)->res;
//   int y2 = ((const struct spike*)p2)->res;
//   if (y1 < y2)
//     return -1;
//   if (y1 > y2)
//     return 1;
//   return 0;
// }



bool check_interval_chronology(string prog_name, 
			       int num_lines, 
			       int* start, 
			       int* end)
{ 
  /* returns true if the intervals are in chronological order
     both within an interval and between intervals
  */
  for(int i = 0; i < num_lines; i++)
    {
      if(start[i] >= end[i])
	{      
	  cerr << prog_name 
	       <<  " check_interval_chronology() found a problem with within interval chronology at index " << i 
	       << "\n"
	       << start[i] << " " << end[i] << '\n';
	  return false;
	}
    }
    for(int i = 1; i < num_lines; i++)
    {
      if(start[i] < end[i-1])
	{      
	  cerr << prog_name 
	       <<  " check_interval_chronology() found a problem with between interval chronology within at index " << i 
	       << "\n"
	       << "start[i]: " << start[i] << " end[i-1]: " << end[i-1] << '\n';
	  return false;
	}
    }
    return true;
}
bool check_interval_chronology_between(string prog_name, 
				      int num_lines, 
				      int* start, 
				      int* end)
{ 
  /* returns true if the intervals are in chronological order
     only between is checked
  */
  for(int i = 1; i < num_lines; i++)
    {
      if(start[i] < end[i-1])
	{      
	  //  cerr << prog_name 
	  //     <<  " check_interval_chronology_between() found a problem with between interval chronology between at index " << i 
	  //     << "\n"
	  //     << "start[i]: " << start[i] << " end[i-1]: " << end[i-1] << '\n';
	  return false;
	}
    }
  return true;
}
bool check_interval_chronology(string prog_name,
			       int data_lines, 
			       int* data_1,
			       int* data_2,
			       int* data_3,
			       int* data_4, 
			       int*data_5)
{
  /* check chronology of intervals, both within and between intervals */
  // check within intervals
  for (int i = 0 ; i < data_lines; i++)
    {
      if (data_1[i]>data_2[i]||data_2[i]>data_3[i]||data_3[i]>data_4[i]||data_4[i]>data_5[i])
	{
	  cerr << prog_name 
	       <<  " problem with interval chronology within at index " << i 
	       << "\n"
	       << data_1[i] << " " << data_2[i] << " " << data_3[i] << " " << data_4[i] << " " << data_5[i] << '\n';
	  return false;
	}
    }
  for(int i = 1; i < data_lines; i++)
    {
      if(data_1[i] < data_5[i-1])
	{      
	  cerr << prog_name 
	       <<  " data_1[i] is smaller than data_5[i-1] index in check_interval_chronology, index: " 
	       << i << ' '
	       << " data_1[i]: " << data_1[i] << " data_5[i-1]: "  << data_5[i-1] << '\n';
	  return false;
	}
    }
  return true;
}
bool check_interval_chronology_within(string prog_name, 
				      int num_lines, 
				      int* start, 
				      int* end)
{ 
  /* returns true if the intervals are in chronological order
     only within interval is checked
  */
  for(int i = 0; i < num_lines; i++)
    {
      if(start[i] >= end[i])
	{      
	  cerr << prog_name 
	       <<  " start is larger or equal to end interval in check_interval_chronology, index: " 
	       << i << '\n'
	       << start[i] << " "  << end[i] << '\n';
	  return false;
	}
    }
    return true;
}
bool check_interval_chronology_start(string prog_name, 
				     int num_lines, 
				     int* start, 
				     int* end)
{ 
  /* return true if the start of intervals are in chronological order*/
  for(int i = 0; i < num_lines-1; i++)
    {
      if(start[i] > start[i+1])
	{      
	  cerr << prog_name 
	       <<  " start is larger than the next start in check_interval_chronology_start, index: " 
	       << i << '\n'
	       << start[i] << " "  << start[i+1] << '\n';
	  return false;
	}
    }
    return true;
}
int get_longest_interval_length(string prog_name, 
				int num_lines, 
				int* start, 
				int* end)
{  
  /*returns the longest interval length*/
  int len=0;
  int longest_interval_length=0;
  for(int i = 0; i < num_lines; i++)
    {
      len=end[i]-start[i];
      if(len>longest_interval_length)
	{
	  longest_interval_length=len;
	}
      
    }
  return longest_interval_length;
}
bool make_sure_interval_ends_before_end_file(string prog_name, 
					     int num_lines, 
					     int* start, 
					     int* end,
					     int file_length)
{
  /* check if the intervals ends are before end of file */
  bool ok = true;
  for(int i = 0; i < num_lines; i++)
    {
      if (start[i]>file_length-1)
	{
	  start[i]=file_length-1;
	  cerr << prog_name << " check_interval_ends_before_file_length\n"
	       << "start[i] < file_length-1\n" 
	       << start[i] <<  "<" << file_length-1 << '\n'
	       << "set to file_length-1\n";
	  ok=false;
	}
      if(end[i]>file_length-1)
	{
	  end[i]=file_length-1;
	  cerr << prog_name << " check_interval_ends_before_file_length\n"
	       << "end[i] < file_length-1\n" 
	       << end[i] << "<" << file_length-1 << '\n'
	       << "set to file_length-1\n";
	  ok=false;
	}
    }
  return ok;
}
bool join_overlapping_and_adjacent_intervals(string prog_name,
					     int* start,
					     int* end,
					     int& num_lines)
{
  /* joins adjacent and overlapping intervals into single intervals

     warning: the arrays start and end and value in num_lines will be modified
  */
  if (!check_interval_chronology_within(prog_name, 
				       num_lines, 
				       start, 
				       end))
    {
      cerr << prog_name << "the intervals can't be joined\n";
      return false;
    }
  // check that start are chronologically orderd
  if (!check_interval_chronology_start(prog_name, 
				       num_lines, 
				       start, 
				       end))
    {
      cerr << prog_name << "the intervals can't be joined\n";
      return false ;
    }
  int* new_start;
  int* new_end;
  new_start = new int [num_lines];
  new_end = new int [num_lines];
  int new_num_lines=0;
  int next_interval;
  for (int i = 0; i < num_lines;i++)
    {
      new_start[new_num_lines]=start[i];
      new_end[new_num_lines]=end[i];
      // check if the end of this interval is after the start of the next
      next_interval=i+1;
      while (next_interval<num_lines && new_end[new_num_lines]>=start[next_interval])
	{
	  new_end[new_num_lines]=end[next_interval];
	  next_interval++;
	}
      new_end[new_num_lines]=end[next_interval-1];
      i=next_interval-1;
      new_num_lines++;
    }
  // copy the results in old array
  for (int i = 0; i < new_num_lines; i++)
    {
      start[i] = new_start[i];
      end[i] = new_end[i];
    }

  num_lines=new_num_lines;
  delete[] new_start;
  delete[] new_end;
  return true;
}
bool join_adjacent_intervals(string prog_name,
			     int* start,
			     int* end,
			     int& num) // num of intervals
{
  /* joins adjacent intervals (end = next start) into single intervals
     
     warning : the arrays and num will be modified
  */
   if (! check_interval_chronology(prog_name,
				  num,
				  start,
				  end))
    {
      return false;
    }
   int index=0;
   int same, j, k;
   for (int i = 0; i < num; i++)
     {
      same=1;
      j=i+1;
      k=i;
      // check if next interval has the same start as 
      while((same==1) && (j < num))
	{
	  if (end[k] == start[j])
	    {
	      same=1;
	      j++;
	      k++;
	    }
	  else
	    {
	      same=0;
	    }
	}
      start[index] = start[i];
      end[index] =  end[j-1];
      i=j-1;
      index++;
    }
  num=index; // to return the number of intervals after joining
  return true;
}
int num_intervals_after_reverse(string prog_name,
				int* start,
				int* end,
				int num_intervals,
				int start_of_first_interval,
				int end_of_last_interval)
{
  int index=0;
  int current_end=-1;
  if (! check_interval_chronology(prog_name,
				  num_intervals,
				  start,
				  end))
    {
      cerr << prog_name << ": at beginning of function num_intervals_after_reverse, problem with chronology\n";
      return -1;
    }
  for (int i = 0; i < num_intervals; i++)
    {
      if (start[i]>start_of_first_interval&&start[i]<end_of_last_interval)
	{
	  current_end=start[i];
	  index++;
	}
      if(start[i]>=end_of_last_interval&&i>0&&end[i-1]<end_of_last_interval)
	{
	  current_end=end_of_last_interval;
	  index++;
	  // exit the loop here
	  i=num_intervals;
	}
    }
  if (current_end < end_of_last_interval && end[num_intervals-1]<end_of_last_interval)
    {
      current_end=end_of_last_interval;
      index++;
    }
   return index;
}

int intervals_after_reverse(string prog_name,
			    int* start,
			    int* end,
			    int num_intervals,
			    int start_of_first_interval,
			    int end_of_last_interval,
			    int* new_start,
			    int* new_end)
{
  if (! check_interval_chronology(prog_name,
				  num_intervals,
				  start,
				  end))
    {
      cerr << prog_name << ": at beginning of function intervals_after_reverse, problem with chronology\n";
      return -1;
    }
  int index=0;
  for (int i = 0; i < num_intervals; i++)
    {
      if (start[i]>start_of_first_interval&&start[i]<end_of_last_interval)
	{
	  // then from start_of_first_interval or previous_end to start or end_of_last_interval
	  if (i>0)
	    {
	      if(end[i-1]>start_of_first_interval)
		{
		  new_start[index]=end[i-1];
		}
	      else
		{
		  new_start[index]=start_of_first_interval;
		}
	    }
	  else
	    { // first intervals
	      new_start[index]=start_of_first_interval;
	    }
	  new_end[index]=start[i];
	  index++;
	}
      if(start[i]>=end_of_last_interval&&i>0&&end[i-1]<end_of_last_interval)
	{
	  if(end[i-1]>start_of_first_interval)
	    {
	      new_start[index]=end[i-1];
	    }
	  else
	    {
	      new_start[index]=start_of_first_interval;
	    }
	  new_end[index]=end_of_last_interval;
	  index++;
	  // exit the loop here
	  i=num_intervals;
	}
    }
  if (new_end[index-1] < end_of_last_interval && end[num_intervals-1]<end_of_last_interval)
    {
      new_start[index]=end[num_intervals-1];
      new_end[index]=end_of_last_interval;
      index++;
    }
  if (! check_interval_chronology(prog_name,
				  index,
				  new_start,
				  new_end))
    {
      cerr << prog_name << ": in function intervals_after_reverse, problem with chronology\n";
      return -1;
    }
  return 0;
}

int num_intervals_after_joining_AND(string prog_name,
				    int* start_1,
				    int* end_1,
				    int num_1,
				    int* start_2,
				    int* end_2,
				    int num_2)
{
  /* gives the number of intervals that would result
     if two lists of intervals were joined in a AND fashon
     this means that a period needs to be covered by both series of intervals
     to be there at the end
     So the number is the number of time two intervals overlap
  */
  if (! check_interval_chronology(prog_name,
				  num_1,
				  start_1,
				  end_1))
    {
      return -1;
    }
  if (! check_interval_chronology(prog_name,
				  num_2,
				  start_2,
				  end_2))
    {
      return -1;
    }
  
  int num_intervals = 0;
  for (int i = 0; i < num_1; i++)
    {
      for (int j = 0 ; j < num_2; j++)
	{
	  // check if there is overlap between the two intervals
	  if ((start_2[j]>=start_1[i] && start_2[j] < end_1[i]) ||
	      (start_1[i]>=start_2[j] && start_1[i] < end_2[j]))
	    {
	      num_intervals++;
	    }
	}
    }
  return num_intervals;
}

bool join_two_lists_of_intervals_AND(string prog_name,
				     int* start_1,
				     int* end_1,
				     int num_1,
				     int* start_2,
				     int* end_2,
				     int num_2,
				     int* start_res,
				     int* end_res)
{
  /* joins intervals using and AND logic
     this means that a period needs to be covered by both series of intervals
     to be there at the end
  */
  if (! check_interval_chronology(prog_name,
				  num_1,
				  start_1,
				  end_1))
    {
      cerr << prog_name << " function join_two_lists_of_intervals_AND, problem with chronology intervals 1\n";
      return false;
    }
  if (! check_interval_chronology(prog_name,
				  num_2,
				  start_2,
				  end_2))
    {
      cerr << prog_name << " function join_two_lists_of_intervals_AND, problem with chronology intervals 2\n";
      return false;
    }
  int index=0;
  for (int i = 0; i < num_1; i++)
    {
      for (int j = 0 ; j < num_2; j++)
	{
	  // check if there is overlap between the two intervals
	  if ((start_2[j]>=start_1[i] && start_2[j] < end_1[i]) ||
	      (start_1[i]>=start_2[j] && start_1[i] < end_2[j]))
	    {
	      // find the beginning of overlap, largest start
	      if (start_1[i]>= start_2[j])
		{
		  start_res[index]=start_1[i];
		}
	      else
		{
		  start_res[index]=start_2[j];
		}
	      // find the end of overlap, smallest end
	      if (end_1[i]<= end_2[j])
		{
		  end_res[index]=end_1[i];
		}
	      else
		{
		  end_res[index]=end_2[j];
		}
	      index++;
	    }
	}
    }
  if (! check_interval_chronology(prog_name,
				  index,
				  start_res,
				  end_res))
    {
      cerr << prog_name << " function join_two_lists_of_intervals_AND, problem with chronology intervals at the end\n";
      return false;
    }
  return true;
}
bool get_phase(string prog_name, int* res, int res_lines, int* beg_cycle, int* end_cycle, int cycle_lines,
	       int* start_interval_index, int* end_interval_index, int interval_lines, double* phase)
{
  /* get the phase of spikes
     work only with data within intervals */
  int c_index = 0;
  int to_start;
  int cycle_length;
  int deg_per_cycle=360;
  set_array_to_value(phase,res_lines,-1);
  /// for every interval
  for(int inter = 0; inter < interval_lines; inter++) 
    {
      if(end_interval_index[inter] > res_lines)
	{
	  cerr << prog_name << " function get_phase(...)\n" 
	       << "end_interval_index[inter] should be smaller or equel to res_lines\n"
	       << " end_interval_index[inter]: " << end_interval_index[inter] << '\n' 
	       << "res_lines: " << res_lines << '\n'
	       << "the function exit now so the data might not be ok\n";
	  return 1;
	}
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes within interval
	{
	  // find the right index for the cycle
	  while( res[j] >= end_cycle[c_index] && c_index < cycle_lines)
	    {c_index++;}
	  // if in the interval;
	  if((res[j] >= beg_cycle[c_index]) && (res[j] < end_cycle[c_index]))
	    {
	      to_start = res[j] - beg_cycle[c_index];
	      cycle_length = end_cycle[c_index]- beg_cycle[c_index];
	      phase[j] = ((double)to_start/(double)cycle_length)*(double)deg_per_cycle;
	    }
	  else
	    {
	      phase[j] = -1;
	    }
	}
    }
  return true;
}
bool make_phase_histograms_all_cells(string prog_name,
				     double* deg_spikes,
				     int* clu,
				     int res_lines,
				     double* histo,
				     int histo_lines,
				     int num_cells,
				     int bins_per_histo,
				     int deg_per_cycle,
				     int num_repetitions)
{
  /* make a phase histogram with the data, we already have the degrees */
  int bin_to_add;
  int pixels_per_bin=deg_per_cycle*num_repetitions/bins_per_histo;
  set_array_to_value (histo, histo_lines,0);
  for (int j = 0; j < res_lines; j++)
    {
      if ((deg_spikes[j]!=-1)&&(deg_spikes[j]>=0)&&(deg_spikes[j]<=360)&&(clu[j]>=1))
	{
	  // if in the interval;
	  for (int r = 0; r < num_repetitions; r++)
	    {
	      bin_to_add=(int)((bins_per_histo*(clu[j]-1)) + 
			       (deg_spikes[j]/pixels_per_bin)) + 
		((bins_per_histo/num_repetitions)*r);
	      
	      assert (bin_to_add>=0&&bin_to_add<histo_lines);
	      histo[bin_to_add]++;
	    }
	}
    }
  return 0;
}

bool make_phase_histograms_all_cells(string prog_name,
				     int* res,
				     int* clu,
				     int res_lines,
				     int* beg_cycle,
				     int* end_cycle,
				     int cycle_lines,
				     double* histo,
				     int histo_lines,
				     int num_cells,
				     int bins_per_histo,
				     int deg_per_cycle,
				     int num_repetitions)
{
  /* make phase histograms for all cells in clu file
     that is faster than doing it only for selected cells
  */
  int c_index=0;
  int to_start;
  int cycle_length;
  double phase;
  int bin_to_add;
  int pixels_per_bin=deg_per_cycle*num_repetitions/bins_per_histo;
  for (int i = 0; i < histo_lines; i++)
    {
      histo[i]=0;
    }
  for (int j = 0; j < res_lines; j++)
    {
      if (res[j]>0 && clu[j]>0) // not the -1 (outside intervals of interest)
	{
	  // find the right index for the cycle
	  while( res[j] >= end_cycle[c_index] && c_index < cycle_lines)
	    {c_index++;}
	  // if in the interval;
	  if((res[j] >= beg_cycle[c_index]) && (res[j] < end_cycle[c_index]))
	    {
	      to_start = res[j] - beg_cycle[c_index];
	      cycle_length = end_cycle[c_index]- beg_cycle[c_index];
	      phase = ((double)to_start/(double)cycle_length)*(double)deg_per_cycle;
	      for (int r = 0; r < num_repetitions; r++)
		{
		  bin_to_add=(int)((bins_per_histo*(clu[j]-1)) + 
				   (phase/pixels_per_bin)) + 
		    ((bins_per_histo/num_repetitions)*r);
		  
		 
		  histo[bin_to_add]++;
		}
	    }
	}
    }
  return 0;
}
bool make_phase_histograms_all_cells(string prog_name,
				     int* res,
				     int* clu,
				     int res_lines,
				     int* cycle_1,
				     int* cycle_2,
				     int* cycle_3,
				     int* cycle_4,
				     int* cycle_5,
				     int cycle_lines,
				     double* histo,
				     int histo_lines,
				     int num_cells,
				     int bins_per_histo,
				     int deg_per_cycle,
				     int num_repetitions)
{
  /* makes phase histograms for all cells in clu file
     that is faster than doing it only for selected cells
     work with 5 point cycles
  */
  int c_index=0;
  int to_start;
  int cycle_length;
  double phase_spike=-1;
  int bin_to_add;
  int pixels_per_bin=deg_per_cycle*num_repetitions/bins_per_histo;
  int deg_per_part=deg_per_cycle/4;
  for (int i = 0; i < histo_lines; i++)
    {
      histo[i]=0;
    }
  for (int j = 0; j < res_lines; j++)
    {
      if (res[j]>0 && clu[j]>0) // if res is -1 or clu is -1, do not consider
	{
	  // find the right index for the cycle
	  while(res[j]>= cycle_5[c_index] && c_index < cycle_lines)
	    {c_index++;}
	  // from zero crossing to trough
	  if((res[j] >= cycle_1[c_index]) && (res[j] < cycle_2[c_index]))
	    {
	      to_start = res[j] - cycle_1[c_index];
	      cycle_length = cycle_2[c_index]- cycle_1[c_index];
	      phase_spike = ((double)to_start/(double)cycle_length)*deg_per_part;
	      assert (phase_spike >= 0 && phase_spike < 90);
	    }
  	  // from trough to zero crossing
	  if((res[j] >= cycle_2[c_index]) && (res[j] < cycle_3[c_index]))
	    {
	      to_start = res[j] - cycle_2[c_index];
	      cycle_length = cycle_3[c_index]- cycle_2[c_index];
	      phase_spike = ((double)to_start/(double)cycle_length)*deg_per_part+deg_per_part*1;
	      assert (phase_spike >= 90 && phase_spike < 180);
	    }
    	  // from zero crossing to peak
	  if((res[j] >= cycle_3[c_index]) && (res[j] < cycle_4[c_index]))
	    {
	      to_start = res[j] - cycle_3[c_index];
	      cycle_length = cycle_4[c_index]- cycle_3[c_index];
	      phase_spike = ((double)to_start/(double)cycle_length)*deg_per_part+deg_per_part*2;
	      assert (phase_spike >= 180 && phase_spike < 270);
	    }
	  
  	  // from the peak to zero crossing
	  if((res[j] >= cycle_4[c_index]) && (res[j] < cycle_5[c_index]))
	    {
	      to_start = res[j] - cycle_4[c_index];
	      cycle_length = cycle_5[c_index]- cycle_4[c_index];
	      phase_spike = ((double)to_start/(double)cycle_length)*deg_per_part+deg_per_part*3;
	      assert (phase_spike >= 270 && phase_spike < 360);
	    }
	  if (res[j] < cycle_1[c_index] || res[j]>= cycle_5[c_index])
	    {
	      phase_spike = -1;
	    }
	  if (phase_spike!=-1)
	    {
	      for (int r = 0; r < num_repetitions; r++)
		{
		  bin_to_add=(int)((bins_per_histo*(clu[j]-1)) +  (phase_spike/pixels_per_bin)) +  ((bins_per_histo/num_repetitions)*r);
		  histo[bin_to_add]++;
		}
	    }
	}
    }
  return 0;
}


int res_value_from_degree(double degree,
			  int cycle_1,
			  int cycle_2)
{
  /* get the res value for a particular degree*/
  if (degree<0||degree>360)
    {
      cerr << "degree (" << degree << ") is out of range in res_value_from_degree\n";
      
      return -1;
    }
  return (int)(cycle_1+((cycle_2-cycle_1)*degree/360));
}

int res_value_from_degree(double degree,
			  int cycle_1,
			  int cycle_2,
			  int cycle_3,
			  int cycle_4,
			  int cycle_5)
{
  /* get the res value for a particular degree*/
  if (degree<0||degree>360)
    {
      cerr << "degree (" << degree << ") is out of range in res_value_from_degree\n";
      return -1;
    }
  else
    {
      if (degree>=0 &&degree <90)
	{
	  degree=degree-0;
	  return (int)(cycle_1+((cycle_2-cycle_1)*degree/90));
	}
      if (degree>=90 &&degree <180)
	{
	  degree=degree-90;
	  return (int)(cycle_2+((cycle_3-cycle_2)*degree/90)); 
	}
      if (degree>=180 &&degree <270)
	{
	  degree=degree-180;
	  return (int)(cycle_3+((cycle_4-cycle_3)*degree/90)); 
	}
      if (degree>=270 &&degree<=360)
	{
	  degree=degree-270;
	  return (int)(cycle_4+((cycle_5-cycle_4)*degree/90)); 
	}
    }
  return -1;
}

bool make_phase_histograms_all_cells_probability(string prog_name,
						 int* res,
						 int* clu,
						 int res_lines,
						 int* beg_cycle,
						 int* end_cycle,
						 int cycle_lines,
						 double* histo,
						 int histo_lines,
						 int num_cells,
						 int bins_per_histo,
						 int deg_per_cycle,
						 int num_repetitions,
						 int* start_interval,
						 int* end_interval,
						 int interval_lines)
{
  /*
    make phase histograms for all cells in clu file
    that is faster than doing it only for selected cells
    will get the probability of spikes at each bin

    warning: the intervals are only used to do the kernel for probability
    not used to remove the spike outside interval
    that needs to be done before this function 
    (maybe by setting res value to -1)
  */
  make_phase_histograms_all_cells(prog_name,
				  res,
				  clu,
				  res_lines,
				  beg_cycle,
				  end_cycle,
				  cycle_lines,
				  histo,
				  histo_lines,
				  num_cells,
				  bins_per_histo,
				  deg_per_cycle,
				  num_repetitions);
  ///////////////////////////////////////////////////////////////////////////////////////
  // make a kernel for the number of time that the bin of the histo was present in the //
  // intervals                                                                         //
  ///////////////////////////////////////////////////////////////////////////////////////

  int num_unique_bins=bins_per_histo/num_repetitions;
  double* kernel = new double[num_unique_bins];
  set_array_to_value(kernel,num_unique_bins,0);
  double degrees_per_bin=360/num_unique_bins;
  double bin_degree_start;
  double bin_degree_end;
  double proportion_in;
  int res_start_bin;
  int res_end_bin;
  int previous_interval=0;
  double* one_histo;
  
  for (int j = 0; j < cycle_lines; j++)
    {
      for (int i = 0; i < num_unique_bins;i++)
	{
	  bin_degree_start=i*degrees_per_bin;
	  bin_degree_end=i*degrees_per_bin+degrees_per_bin;
	  // find the res values for the bin degree
	  res_start_bin=res_value_from_degree(bin_degree_start,
					      beg_cycle[j],
					      end_cycle[j]);

	  res_end_bin=res_value_from_degree(bin_degree_end,
					    beg_cycle[j],
					    end_cycle[j]);
	  // check if the the bin was in valid intervals
	  for (int k = previous_interval; k < interval_lines; k++)
	    {
	      // go directly to the relevent interval
	      while (res_end_bin>end_interval[k])
		{
		  k++;
		}
	      if (k>0)
		{
		  previous_interval=k-1;
		}
	      else
		{
		  previous_interval=0;
		}
	      // find the proportion of the bin that was in the valid interval and add 
	      /// bin:          ****
	      /// interval:       **********
	      if (res_start_bin<start_interval[k]&&
		  res_end_bin>=start_interval[k]&&
		  res_end_bin<=end_interval[k])
		{
		  proportion_in=(res_end_bin-start_interval[k])/(res_end_bin-res_start_bin); //overlap/bin size
		  kernel[i]=kernel[i]+proportion_in;
		}
	      /// bin:              ****
	      /// interval:       **********
	      if (res_start_bin>=start_interval[k]&&res_end_bin<=end_interval[k])
		{
		  kernel[i]++; // bin entirely in the cycle, add 1
		}
	      /// bin:                   ****
	      /// interval:       **********
	      if (res_start_bin>=start_interval[k]&&
		  res_start_bin<=end_interval[k]&&
		  res_end_bin>end_interval[k])
		{
		  proportion_in=(end_interval[k]-res_start_bin)/(res_end_bin-res_start_bin); //overlap/bin size
		  kernel[i]=kernel[i]+proportion_in;
		}
	      /// bin:      *******************
	      /// interval:    *****
	      if (res_start_bin<start_interval[k]&&
		  res_end_bin>end_interval[k])
		{
		  proportion_in=(end_interval[k]-start_interval[k])/(res_end_bin-res_start_bin);// interval/bin size
		  kernel[i]=kernel[i]+proportion_in;
		}
	      //// bin:    ***
	      //// interval:      *****
	      if (res_end_bin<start_interval[k])
		{
		  // because intervals are chronologically organized
		  // there is no need to check the next intervals
		  k=interval_lines;
		}
	    }
	}
    }
  // now divide the value in the histo by the kernel that was just made
  
  for (int i = 0; i < num_cells; i++)
    {
      one_histo=(histo+bins_per_histo*i); // for that cell
      for (int j = 0; j < num_unique_bins;j++)
	{
	  for (int k= 0; k < num_repetitions; k++)
	    {
	      if (kernel[j]!=0)
		{
		  	  one_histo[j+(k*num_unique_bins)]=one_histo[j+(k*num_unique_bins)]/kernel[j];
		}
	      else 
		{
		  one_histo[j+(k*num_unique_bins)]=0;
		}
	    }
	}
    }
  delete[] kernel;
  return 0;
}

bool make_phase_histograms_all_cells_probability(string prog_name,
						 int* res,
						 int* clu,
						 int res_lines,
						 int* cycle_1,
						 int* cycle_2,
						 int* cycle_3,
						 int* cycle_4,
						 int* cycle_5,
						 int cycle_lines,
						 double* histo,
						 int histo_lines,
						 int num_cells,
						 int bins_per_histo,
						 int deg_per_cycle,
						 int num_repetitions,
						 int* start_interval,
						 int* end_interval,
						 int interval_lines)
{
  /*
    make phase histograms for all cells in clu file
    that is faster than doing it only for selected cells
    will get the probability of spikes at each bin

    warning : the intervals are only used to do the kernel for probability
              not used to remove the spike outside interval
              that needs to be done before this function
  */
  make_phase_histograms_all_cells(prog_name,
				  res,
				  clu,
				  res_lines,
				  cycle_1,
				  cycle_2,
				  cycle_3,
				  cycle_4,
				  cycle_5,
				  cycle_lines,
				  histo,
				  histo_lines,
				  num_cells,
				  bins_per_histo,
				  deg_per_cycle,
				  num_repetitions);

  // need to divide each bin of the histograms by the number of valid cycles
  // taking into account that only data within the intervals are wanted
  int num_unique_bins=bins_per_histo/num_repetitions;
  double* kernel = new double[num_unique_bins];
  set_array_to_value(kernel,num_unique_bins,0);
  double degrees_per_bin=360/num_unique_bins;
  double bin_degree_start;
  double bin_degree_end;
  double proportion_in;
  int res_start_bin;
  int res_end_bin;
  int previous_interval=0;
  double* one_histo;


  ///////////////////////////////////////////////////////////////////////////////////////
  // make a kernel for the number of time that the bin of the histo was present in the //
  // intervals                                                                         //
  ///////////////////////////////////////////////////////////////////////////////////////
  for (int j = 0; j < cycle_lines; j++)
    {
      
      for (int i = 0; i < num_unique_bins;i++)
	{
	  bin_degree_start=i*degrees_per_bin;
	  bin_degree_end=i*degrees_per_bin+degrees_per_bin;
	  // find the res values for the bin degree
	  res_start_bin=res_value_from_degree(bin_degree_start,
					      cycle_1[j],
					      cycle_2[j],
					      cycle_3[j],
					      cycle_4[j],
					      cycle_5[j]);
	  res_end_bin=res_value_from_degree(bin_degree_end,
					    cycle_1[j],
					    cycle_2[j],
					    cycle_3[j],
					    cycle_4[j],
					    cycle_5[j]);
	  // check if the the bin was in valid intervals
	  for (int k = previous_interval; k < interval_lines; k++)
	    {
	      // go directly to the relevent interval
	      while (res_end_bin>end_interval[k]&&k<interval_lines)
		{
		  k++;
		}
	      if (k>0)
		{
		  previous_interval=k-1;
		}
	      else
		{
		  previous_interval=0;
		}
	      // find the proportion of the bin that was in the valid interval and add 
	      /// bin:          ****
	      /// interval:       **********
	      if (res_start_bin<start_interval[k]&&
		  res_end_bin>=start_interval[k]&&
		  res_end_bin<=end_interval[k])
		{
		  proportion_in=(res_end_bin-start_interval[k])/(res_end_bin-res_start_bin); //overlap/bin size
		  kernel[i]=kernel[i]+proportion_in;
		}
	      /// bin:              ****
	      /// interval:       **********
	      if (res_start_bin>=start_interval[k]&&res_end_bin<=end_interval[k])
		{
		  kernel[i]++; // bin entirely in the cycle, add 1
		}
	      /// bin:                   ****
	      /// interval:       **********
	      if (res_start_bin>=start_interval[k]&&
		  res_start_bin<=end_interval[k]&&
		  res_end_bin>end_interval[k])
		{
		  proportion_in=(end_interval[k]-res_start_bin)/(res_end_bin-res_start_bin); //overlap/bin size
		  kernel[i]=kernel[i]+proportion_in;
		}
	      /// bin:      *******************
	      /// interval:    *****
	      if (res_start_bin<start_interval[k]&&
		  res_end_bin>end_interval[k])
		{
		  proportion_in=(end_interval[k]-start_interval[k])/(res_end_bin-res_start_bin);// interval/bin size
		  kernel[i]=kernel[i]+proportion_in;
		}
	      //// bin:    ***
	      //// interval:      *****
	      if (res_end_bin<start_interval[k])
		{
		  // because intervals are chronologically organized
		  // there is no need to check the next intervals
		  k=interval_lines;
		}
	    }
	}  
    }

  // now divide the value in the histo by the kernel that was just made
  for (int i = 0; i < num_cells; i++)
    {
      one_histo=(histo+bins_per_histo*i); // for that cell
      for (int j = 0; j < num_unique_bins;j++)
	{
	  for (int k= 0; k < num_repetitions; k++)
	    {
	      if (kernel[j]!=0)
		{
		  one_histo[j+(k*num_unique_bins)]=one_histo[j+(k*num_unique_bins)]/kernel[j];
		}
	      else 
		{
		  one_histo[j+(k*num_unique_bins)]=0;
		}
	    }
	}
    }
  delete[] kernel;
  return 0;
}

bool res_index_for_one_interval(string prog_name,
				int start,
				int end,
				int res_lines,
				int* res,
				int& start_interval_index,
				int& end_interval_index)
{
  /* gives the res index for the beginning and end of one int
     
     check that the res values are between 0 and last res value */
  int max_res=res[res_lines-1];
  int max_start=start;
  int max_end=end;
  if (max_start > max_res + 1)
    {
      cerr << "Start of an interval is larger than max res value\n"
	   << "function res_index_for_one_interval() called by "<< prog_name << "\n";
      return false;
    }
  if ( max_end > max_res + 1)
    {
      cerr << "End of an interval is larger than max res value\n"
	   << "function res_index_for_one_interval() called by "<< prog_name << "\n";
      return false;
    }
  start_interval_index=0;
  end_interval_index=res_lines;
  for(int j=0; j < res_lines; j++)
    {
      if(res[j] > start)
	{
	  start_interval_index = j;
	  j = res_lines;
	}
    }
  for(int j= 0; j < res_lines; j++)
    {
      if(res[j]>= end)
	{
	  end_interval_index = j-1;
	  j = res_lines;
	}
    }
  return true;
}

bool res_index_for_intervals(string prog_name,
			     int& interval_lines,
			     int* start, 
			     int* end, 
			     int res_lines, 
			     int* res, 
			     int* start_interval_index,
			     int* end_interval_index)
{
  /* gives the res index for the beginning and end of each intervals*/
  // the values at start_interval_index and end_interval_index are within the intervals
  // if not chronologically sorted, that takes more time
  int max_res=res[res_lines-1];
  int max_start=find_max(interval_lines, start);
  int max_end=find_max(interval_lines, end);
  int invalid_int;
  int pre_end_index;
  int start_looping_index;

  // check that the intervals are in the recorded time
  if ((max_start > max_res + 1)||(max_end>max_res+1))
    {
      invalid_int=0;
      for (int i = 0; i < interval_lines;i++)
	{
	  if ((start[i]< max_res)&&(end[i]>max_res))
	    {
	      end[i]=max_res;
	    }
	  if (start[i]> max_res)
	    {
	      cerr << prog_name << ", invalid interval because start is larger than largest res value\n"
		   << "start[i]:" << start[i] << " end[i]:" << end[i] << " max_res:" << max_res << '\n';
	      invalid_int++;
	    }
	}
      interval_lines=interval_lines-invalid_int;
      if (invalid_int>0)
	{
	  // this assumes that the intervals are chronologically ordered
	  cerr << prog_name << ", start of an interval is larger than largest res value\n"
	       << "function res_index_from_intervals()"<< "\n";
	  cerr << invalid_int << " intervals have been eliminated\n";
	}
    }

  if(! check_interval_chronology_within(prog_name, 
					interval_lines, 
					start, 
					end))
    {
      // chronologically is fucked within intervals, stop there because makes no sense
      cerr << "res index for intervals check_interval_chronology_within returned false\n";
      cerr << prog_name << ", chronology within intervals is wrong in res_index_for_intervals()\n";
      return false; 
    }

  /// depending on whether the intervals are chronologically organized /// 
  if(! check_interval_chronology_between(prog_name, 
					 interval_lines, 
					 start, 
					 end))
    {
      // chronology between interval not assumed, slows things down a bit
      for(int i = 0; i < interval_lines; i++)
	{ 
	  start_interval_index[i]=0;
	  end_interval_index[i]=res_lines;
	  
	  // find at which approximate res index you should start to loop
	  if (start[i]<res[res_lines/2])
	    {
	      if (start[i]<res[res_lines/4])
		{
		  start_looping_index=0;
		}
	      else
		{
		  start_looping_index=res_lines/4;
		}
	    }
	  else
	    {
	      if (start[i]>=res[(res_lines*3)/4])
		{
		  start_looping_index=(res_lines*3)/4;
		}
	      else
		{
		  start_looping_index=res_lines/2;
		}
	    }
	  
	  for(int j=start_looping_index; j < res_lines; j++)
	    {
	      if(res[j] >= start[i])
		{
		  start_interval_index[i] = j;
		  j = res_lines;
		}
	    }
	  for(int j=start_interval_index[i]; j < res_lines; j++)
	    {
	      if(res[j]>= end[i])
		{
		  end_interval_index[i] = j-1;
		  j = res_lines;
		}
	    }
	}
    }
  else // that is chronology between and within interval is assumed, speed up the loop
    {
      for(int i = 0; i < interval_lines; i++)
	{ 
	  start_interval_index[i]=0;
	  end_interval_index[i]=res_lines;
	  if (i==0)
	    {	 
	      pre_end_index=0;
	    }
	  else
	    {
	      pre_end_index=end_interval_index[i-1];
	    }
	  // find the start index
	  for(int j= pre_end_index; j < res_lines; j++)
	    {
	      if(res[j] > start[i])
		{
		  start_interval_index[i] = j;
		  j = res_lines;
		}
	    }
	  // find the end index
	  for(int j= pre_end_index; j < res_lines; j++)
	    {
	      if(res[j]>=end[i])
		{
		  end_interval_index[i] = j-1;
		  j = res_lines;
		}
	    }
	}
    }
  return true;
}


bool window_inside_interval(int interval_lines, // num intervals
			    int* start_interval, // start of intervals
			    int* end_interval, // end of intervals
			    int start_window, // is that in the previous intervals
			    int end_window) // is that in the previous intervals
{
  /* retruns true if the window is entirely in an interval */
  for (int i = 0; i < interval_lines; i++)
    {
      // if both the start and end is within an interval, return true;
      if (start_window>=start_interval[i] && start_window<=end_interval[i] &&
	  end_window>=start_interval[i] && end_window <= end_interval[i])
	{
	  return true;
	}
    }
  return false;
}

bool set_res_outside_interval_to_minus_one(int interval_lines,
					   int* start_interval_index,
					   int* end_interval_index,
					   int res_lines,
					   int* res)
{
  /*set the value in the res array to -1 if outside the intervals */
  // values at start_interval_index and end_interval_index are within intervals

  for(int i =0; i < interval_lines; i++)
    {
      if (i==0)// first interval, remove what was before the start
	{
	  for (int j = 0; j < start_interval_index[i]; j++)
	    {
	      res[j]=-1;
	    }
	}
      else // not first interval, remove from end of previous to start of current interval
	{
	  // end_interval_index[i-1]+1, is the first res value after the previous interval
	  for (int j = end_interval_index[i-1]+1; j < start_interval_index[i]; j++)
	    {
	      res[j]=-1;
	    }
	}
      if(i==interval_lines-1) // last interval, remove all after
	{
	  for (int j = end_interval_index[i]+1; j < res_lines; j++)
	    {
	      res[j]=-1;
	    }
	}
    }
  return true;
}

bool set_res_not_inside_interval_to_minus_one(int interval_lines,
					      int* start_interval_index,
					      int* end_interval_index,
					      int res_lines,
					      int* res)
{
  /*set the value in the res array to -1 if not inside the interval */
  // values at start_interval_index and end_interval_index are not inside and set to -1

  for(int i =0; i < interval_lines; i++)
    {
      if (i==0)// first interval, remove what was before the start, including that equals to the start because not inside
	{
	  for (int j = 0; j <= start_interval_index[i]; j++)
	    {
	      res[j]=-1;
	    }
	}
      else // not first interval, remove from end of previous to start of current interval
	{
	  // end_interval_index[i-1], is the first res value after the previous interval
	  for (int j = end_interval_index[i-1]; j <= start_interval_index[i]; j++)
	    {
	      res[j]=-1;
	    }
	}
      if(i==interval_lines-1) // last interval, remove all after
	{
	  for (int j = end_interval_index[i]; j < res_lines; j++)
	    {
	      res[j]=-1;
	    }
	}
    }
  return true;
}




void are_spikes_within_intervals(int* res, int res_lines,int* start_interval_index,int* end_interval_index,int interval_lines,bool* spike_is_inside)
{
  // new function 01.06.2012, not tested

  // by default, all spikes are within
  for (int i = 0; i < res_lines; i++)
    {
      spike_is_inside[i]=true;
    }

  // set spikes outside to false
  for (int i = 0 ; i < interval_lines; i++)
    {
      if (i==0)// first interval, what was before is outside
	{
	  for (int j = 0; j < start_interval_index[i]; j++)
	    {
	      spike_is_inside[j]=false;
	    }
	}
      else // not first interval, remove from end of previous to start of current interval
	{
	  for (int j = end_interval_index[i-1]+1; j < start_interval_index[i]; j++)
	    {
	      spike_is_inside[j]=false;
	    }
	}
      if(i==interval_lines-1) // last interval, remove all after
	{
	  for (int j = end_interval_index[i]+1; j < res_lines; j++)
	    {
	      spike_is_inside[j]=false;
	    }
	}
    }
}



bool get_mean_phase_in_position_bands(string prog_name,
				      int target_cell,
				      int* clu,
				      double* phase,
				      double* x_spike,
				      int array_size, 
				      int num_field_divisions,
				      double* results,
				      double num_pixels_per_division)
{
  /* get the phase of spikes in different position bins */
  double x_start;
  double x_end;
  double* phase_one;
  int num_phase_one;
  phase_one = new double [array_size];
  for (int i = 0; i < num_field_divisions; i++)
    {
      x_start=i*num_pixels_per_division;
      x_end=(i+1)*num_pixels_per_division;
      num_phase_one=0;
      for (int j = 0; j < array_size; j++)
	{
	  if (clu[j]==target_cell && x_spike[j]>=x_start && x_spike[j]<x_end && phase[j]!=-1)
	    {
	      phase_one[num_phase_one]=phase[j];
	      num_phase_one++;
	    }
	}
      degree_to_radian(prog_name, phase_one, num_phase_one);
      results[i]= radian_to_degree(mean_direction(prog_name, phase_one, num_phase_one));
    }
  delete[] phase_one;
  return true;
}
bool get_vector_length_in_position_bands(string prog_name,int target_cell,int* clu,double* phase, double* x_spike,int array_size, int num_field_divisions, double* results, double num_pixels_per_division)
{
  /* get the vector length of spikes in different position bins */
  double x_start;
  double x_end;
  double* phase_one;
  int num_phase_one;
  phase_one = new double [array_size];
  for (int i = 0; i < num_field_divisions; i++)
    {
      x_start=i*num_pixels_per_division;
      x_end=(i+1)*num_pixels_per_division;
      num_phase_one=0;
      for (int j = 0; j < array_size; j++)
	{
	  if (clu[j]==target_cell && x_spike[j]>=x_start && x_spike[j]<x_end && phase[j]!=-1)
	    {
	      phase_one[num_phase_one]=phase[j];
	      num_phase_one++;
	    }
	}

      // get the vector length here
      degree_to_radian(prog_name, phase_one, num_phase_one);
      results[i]=mean_vector_length(prog_name,phase_one,num_phase_one);
    }
  delete[] phase_one;
  return true;


}
bool spike_phase(string prog_name,
		 int* beg_cycle,
		 int* end_cycle,
		 int cycle_lines,
		 int* res,
		 int res_lines,
		 double* phase_spike)
{
  /* get the phase of spikes 
     
     warning : assumes chronology of cycles
  */
  int c_index=0;
  int to_start;
  int cycle_length;
  int deg_per_cycle=360;
  for (int j = 0; j < res_lines; j++)
    {
      if (res[j]!=-1) 
	{			 
	  // find the right index for the cycle
	  while( res[j] >= end_cycle[c_index] && c_index < cycle_lines)
	    {c_index++;}
	  // if in the interval;
	  if((res[j] >= beg_cycle[c_index]) && (res[j] < end_cycle[c_index]))
	    {
	      to_start = res[j] - beg_cycle[c_index];
	      cycle_length = end_cycle[c_index]- beg_cycle[c_index];
	      phase_spike[j] = ((double)to_start/(double)cycle_length)*deg_per_cycle;
	      assert (phase_spike[j] >= 0 && phase_spike[j] < 360);
	    }
	  else
	    {
	      phase_spike[j] = -1;
	    }
	}
      else
	{
	  phase_spike[j]=-1;
	}
    }
  return true; 
}
bool spike_phase(string prog_name,
		 int* cycle_1,
		 int* cycle_2,
		 int* cycle_3,
		 int* cycle_4,
		 int* cycle_5,
		 int cycle_lines,
		 int* res,
		 int res_lines,
		 double* phase_spike)
{
  /* get the phase of spikes 
     
     warning : assumes chronology of cycles
  */
  int c_index=0; 
  int to_start;
  int cycle_length;
  int deg_per_cycle=360;
  int deg_per_part=deg_per_cycle/4;
  for (int j = 0; j < res_lines; j++)
    {
      if (res[j]!=-1) 
	{	
	  
	  // find the right index for the cycle
	  while( res[j] >= cycle_5[c_index] && c_index < cycle_lines)
	    {c_index++;}
	  // if the spike is in that cycle
	  if((res[j] >= cycle_1[c_index]) && (res[j] < cycle_2[c_index]))
	    {
	      to_start = res[j] - cycle_1[c_index];
	      cycle_length = cycle_2[c_index]- cycle_1[c_index];
	      phase_spike[j] = ((double)to_start/(double)cycle_length)*(double)deg_per_part;
	      assert (phase_spike[j] >= 0 && phase_spike[j] < 90);
	    }
  	  // if the spike is in that cycle
	  if((res[j] >= cycle_2[c_index]) && (res[j] < cycle_3[c_index]))
	    {
	      to_start = res[j] - cycle_2[c_index];
	      cycle_length = cycle_3[c_index]- cycle_2[c_index];
	      phase_spike[j] = ((double)to_start/(double)cycle_length)*deg_per_part+90;
	      assert (phase_spike[j] >= 90 && phase_spike[j] < 180);
	    }

    	  // if the spike is in that cycle
	  if((res[j] >= cycle_3[c_index]) && (res[j] < cycle_4[c_index]))
	    {
	      to_start = res[j] - cycle_3[c_index];
	      cycle_length = cycle_4[c_index]- cycle_3[c_index];
	      phase_spike[j] = ((double)to_start/(double)cycle_length)*deg_per_part+180;
	      assert (phase_spike[j] >= 180 && phase_spike[j] < 270);
	    }
	  
  	  // if the spike is in that cycle
	  if((res[j] >= cycle_4[c_index]) && (res[j] < cycle_5[c_index]))
	    {
	      to_start = res[j] - cycle_4[c_index];
	      cycle_length = cycle_5[c_index]- cycle_4[c_index];
	      phase_spike[j] = ((double)to_start/(double)cycle_length)*deg_per_part+270;
	      assert (phase_spike[j] >= 270 && phase_spike[j] < 360);
	    }
	  if ((res[j] < cycle_1[c_index])||(res[j]>cycle_5[c_index]))
	    {
	      phase_spike[j] = -1;
	    }
	}
      else
	{
	  phase_spike[j]=-1;
	}
    }
  return true; 
}
bool spike_phase(string prog_name,
		 int* beg_cycle,
		 int* end_cycle,
		 int cycle_lines,
		 int* res,
		 int res_lines,
		 double* phase_spike,
		 int* start_interval,
		 int* end_interval,
		 int interval_lines)
{
  /* get the phase of spikes that are within intervals 
   
     warning: cycles should be in chronological order */
  int c_index=0; 
  int to_start;
  int cycle_length;
  int deg_per_cycle=360;
  // get the res index for the intervals
  int* start_interval_index;
  int* end_interval_index;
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
  // set all the phase to -1
  set_array_to_value(phase_spike,res_lines,-1);
  for (int k = 0; k < interval_lines; k++)
    {
      for (int j = start_interval_index[k]; j <= end_interval_index[k]; j++)
	{
	  if (res[j]!=-1) 
	    {			 
	      // find the right index for the cycle
	      while( res[j] >= end_cycle[c_index] && c_index < cycle_lines)
		{c_index++;}
	      // if in the interval;
	      if((res[j] >= beg_cycle[c_index]) && (res[j] < end_cycle[c_index]))
		{
		  to_start = res[j] - beg_cycle[c_index];
		  cycle_length = end_cycle[c_index]- beg_cycle[c_index];
		  phase_spike[j] = ((double)to_start/(double)cycle_length)*deg_per_cycle;
		  assert (phase_spike[j] >= 0 && phase_spike[j] < 360);
		}
	    }
	}
    }
  delete[] start_interval_index;
  delete[] end_interval_index;
  return true; 
}
double get_firing_rate(string prog_name,
		       int target_clu,
		       int* res,
		       int* clu,
		       int res_lines,
		       int start_time,
		       int end_time,
		       int res_sampling_rate)
{
  /* calculate the firing rate for an interval of time */
  if (start_time>=end_time)
    {
      cerr << prog_name << " start_time >= end_time in function get_firing_rate()" << '\n';
      return -1;
    }
  double window_sec=(double)(end_time-start_time)/res_sampling_rate;
  int num_spk=0;
  for (int i = 0; i < res_lines; i++)
    {
      if (res[i]>=start_time&&res[i]<=end_time&&clu[i]==target_clu)
	{
	  num_spk++;
	}
      if (res[i]>end_time)
	{// exit loop
	  i=res_lines;
	}
    }
  return (double)num_spk/window_sec;
}

bool bootstrap_multimodal_circular(string prog_name,
				   double* deg_spike,
				   int* clu,
				   int res_lines,
				   int num_cells, // in the clu file
				   int num_modes_null_hypothesis,
				   int num_bootstrapping_cycles,
				   double* results_p,
				   double* results_z,
				   int* cells, // list of cells of interest
				   int cell_lines) // how many cells of interest
  
{
  /*
    bootstraping method to test if a sample has more than "num_modes_null_hypothesis" modes
    based on Senior et al. 2008
    
    1) first create a phase histogram with 720 deg
    2) find the minimum smoothing so that the phase histogram has num_modes_null_hypothesis modes
    3) then do the bootstrapping: 3.1 samples from the unimodal distribution
    3.2 find the minimum smoothing to make the random sample unimodal
    3.3 repeat 3.1 and 3.2 to get a distribution of minimum smoothing         
    4) calculate the probability of having to smooth like at step 2 when sampling from unimodal distribution
  */
  int num_repetitions=2;
  int num_bins_one_histo;
  int num_bins_total;
  double* one_histo;
  double* all_histo;
  double* smooth_histo;
  double min_smoothing;
  double* min_smoothing_shuffle;
  bool is_unimodal;
  int num_modes;
  int sum_histo;
  double* population_array;
  double* sample_array; // for bootstrap
  int* fake_clu;
  int index_population;
  int deg_per_bin=5;
  double prob_of_min_smoothing_in_shuffle;
  int target_cell;
  double smoothing_step=.1;
  srand((unsigned)time(0));
  set_array_to_value(results_p,num_cells,-1);
  set_array_to_value(results_z,num_cells,-1);
  if (360%deg_per_bin!=0)
    {
      cerr << prog_name << " in function bootstrap_multimodal_circular\n"
	   << "deg_per_bin !=0, deg_per_bin = " << deg_per_bin << '\n';
      return -1;
    }
  if (num_bootstrapping_cycles<10)
    {
      cerr << prog_name << " in function bootstrap_multimodal_circular\n"
	   << "num_bootstrapping_cycles < 10 " << num_bootstrapping_cycles << '\n';
      return -1;
    }
  if (num_modes_null_hypothesis<1)
    {
      cerr << prog_name << " in function bootstrap_multimodal_circular\n"
	   << "num_modes_null_hypothesis < 1 " << num_modes_null_hypothesis << '\n';
      return -1;
    }
  if (num_cells<cell_lines)
    {
      cerr << prog_name << " in function bootstrap_multimodal_circular\n"
	   << "num_cells <= cell_lines \n";
      return -1;
    }
  num_bins_one_histo=360/deg_per_bin*num_repetitions;
  num_bins_total=num_bins_one_histo*num_cells;
  all_histo= new double [num_bins_total];
  smooth_histo = new double [num_bins_one_histo];
  // first make an histogram with the circular data, 2 repetitions in histogram
  // does it for all the clu in the clu file
  make_phase_histograms_all_cells(prog_name,
				  deg_spike,
				  clu,
				  res_lines,
				  all_histo,
				  num_bins_total,
				  num_cells,
				  num_bins_one_histo,
				  360,
				  num_repetitions);
  // do that only for the cells in the list
  for (int i = 0; i < cell_lines; i++)
    {
      target_cell=cells[i]; // the index of that cell in histo is target_cell-1
      
      // do a while loop from no smoothing to more smoothing until unimodal
      // min_smoothing_sd=h1
      one_histo=all_histo+(target_cell-1)*num_bins_one_histo;
      min_smoothing=0-smoothing_step;
      is_unimodal=false;
      while(is_unimodal==false)
	{ // increase the smoothing
	  min_smoothing=min_smoothing+smoothing_step;
	  // copy the original histogram
	  for (int j = 0 ; j < num_bins_one_histo; j++)
	    {
	      smooth_histo[j]=one_histo[j];
	    }
	  // smooth the histogram by min_smoothing amount
	  
	  smooth_double_gaussian(prog_name,
				 smooth_histo, 
				 num_bins_one_histo,
				 min_smoothing,
				 -1.0);
	  // check if the histogram (that has 2 repetitions) is unimodal
	  num_modes=num_modes_circular_histogram(prog_name,
						 smooth_histo,
						 num_bins_one_histo,
						 num_repetitions);
	  if(num_modes==num_modes_null_hypothesis)
	    {
	      is_unimodal=true;
	    }
	}
      // then make an array with the spike degree that we have in the smoothed unimodal distribution
      sum_histo=0;
      for (int j = 0; j < num_bins_one_histo;j++)
	{
	  sum_histo=sum_histo+(int)smooth_histo[j]; // lost of information by throwing decimal values away
	}
      population_array= new double[sum_histo];
      sample_array= new double[sum_histo];
      fake_clu = new int[sum_histo];
      index_population=0;
      for (int k = 0; k < num_bins_one_histo;k++)
	{
	  for (int j = 0; j < (int)smooth_histo[k];j++)
	    {
	      population_array[index_population]=deg_per_bin*k+(deg_per_bin/2);
	      index_population++;
	    }
	}
      // do the bootstrapping 
      min_smoothing_shuffle = new double[num_bootstrapping_cycles];
      for(int k = 0; k < num_bootstrapping_cycles;k++)
	{
	  // select random phases from the population
	  for (int j = 0; j < sum_histo; j++)
	    {
	      // get a random index from 0 to sum_histo-1
	      index_population=rand()%sum_histo;
	      sample_array[j]=population_array[index_population];
	      fake_clu[j]=1;
	    }
	  // make a histogram, use a fake clu file so that you do only one histogram
	  make_phase_histograms_all_cells(prog_name,
					  sample_array,
					  fake_clu,
					  sum_histo,
					  one_histo,
					  num_bins_one_histo,
					  1,
					  num_bins_one_histo,
					  360,
					  num_repetitions);
	  // now smooth untill it is unimodal
	  min_smoothing_shuffle[k]=0-smoothing_step;
	  is_unimodal=false;
	  while(is_unimodal==false)
	    {
	      // increase the smoothing
	      min_smoothing_shuffle[k]=min_smoothing_shuffle[k]+smoothing_step;
	      // copy the sample histogram
	      for (int j = 0 ; j < num_bins_one_histo; j++)
		{
		  smooth_histo[j]=one_histo[j];
		}
	      // smooth the histogram by min_smoothing amount
	      smooth_double_gaussian(prog_name,
				     smooth_histo, 
				     num_bins_one_histo,
				     min_smoothing_shuffle[k],
				     -1.0);
	      // check if the histogram (that has 2 repetitions) is unimodal
	      num_modes=num_modes_circular_histogram(prog_name,
						     smooth_histo,
						     num_bins_one_histo,
						     num_repetitions);
	      if(num_modes<=num_modes_null_hypothesis)
		{
		  is_unimodal=true;
		}
	      if (min_smoothing_shuffle[k]==100)
		{
		  for (int j = 0; j < num_bins_one_histo;j++)
		    {
		      cout << j << " " << smooth_histo[k] << '\n';
		    }
		  return 1;
		}
	    }
	}
      // end of the shuffling
      // check the probability to obtain h1 in the h2 distribution
      prob_of_min_smoothing_in_shuffle = 0;
      for(int k = 0; k < num_bootstrapping_cycles;k++)
	{
	  if (min_smoothing_shuffle[k]>=min_smoothing)
	    {
	      prob_of_min_smoothing_in_shuffle++;
	    }
	}
      prob_of_min_smoothing_in_shuffle=prob_of_min_smoothing_in_shuffle/num_bootstrapping_cycles;
      results_p[target_cell-1]=prob_of_min_smoothing_in_shuffle;
      results_z[target_cell-1]= z_score(num_bootstrapping_cycles,
					min_smoothing,
					min_smoothing_shuffle
					,-1);
      delete [] min_smoothing_shuffle;
      delete [] fake_clu;
      delete [] population_array;
      delete [] sample_array; 
    }
  // if the probability is smaller than 0.05, then consider that 
  // the sample has more than the number of tested modes
  delete[] all_histo;
  delete[] smooth_histo;
  return 0;
}

int shift_spike_train(int* res, int* clu,int res_lines, int res_sampling_rate, int min_shift_ms)
{
  // move the spikes on the path of the animal. 
  // this makes more sense if there are only one environment in the data
  // you should call srand((unsigned)time(0)) before calling that if you want
  // different results each time you run it
  // the res and arrays are changed
  int* r;
  int* c;
  int min_shift, shift, max_res,points_to_wrap, points_in_place;
  max_res=find_max(res_lines,res);
  min_shift=(double)min_shift_ms*(double)res_sampling_rate/1000;

  if(min_shift>max_res/2)
    {
      cerr << "shift_spike_train: min_shift (" << min_shift << ") too large for the max_res/2 (" << max_res/2 << " )\n";
    }

  shift=rand()%(max_res-min_shift*2);
  shift=shift+min_shift;
  //  cerr << "shift: " << shift <<  " shift ms: " << shift/res_sampling_rate*1000 << " trial: " << max_res << '\n';

  r = new int[res_lines];
  c = new int[res_lines];

  points_to_wrap=0;
  for(int i = 0; i < res_lines; i++)
    {
      // copy the clu data
      c[i]=clu[i];
      // add the shift to res values
      if(res[i]+shift<max_res)
	{
	  r[i]=res[i]+shift;
	}
      else
	{
	  r[i]=(res[i]+shift)-max_res;
	  points_to_wrap++;
	}
    }
  
  // for ( int i = 0 ; i< res_lines; i++)
  //   {
  //     cerr << res[i] << " " << r[i] << " " << clu[i] << " " << c[i] << '\n';
  //   }
  // wrap the res and clu
  points_in_place=res_lines-points_to_wrap;
  //  cerr << "points_in_place: " << points_in_place << " points_to_wrap: " << points_to_wrap << '\n';

  for(int i = 0; i < res_lines; i++)
    {
      if(i<points_in_place)
	{
	  res[i+points_to_wrap]=r[i];
	  clu[i+points_to_wrap]=c[i];
	}
      else
	{
	  res[i-points_in_place]=r[i];
	  clu[i-points_in_place]=c[i];
	}
    }

  // for ( int i = 0 ; i< res_lines; i++)
  //   {
  //     //      cerr << res[i] << " " << clu[i] << '\n';
  //   }

  delete[] r;
  delete[] c;
  return 0;
}

int keed_spikes_withing_burst(int* res, int* clu, int res_lines, int res_sampling_rate, double burst_threshold_ms)
{
  int num_spikes=0;
  int max_diff=(int)(burst_threshold_ms*(double)res_sampling_rate/1000.0);
  int j;
  int* r=new int[res_lines];
  int* c=new int[res_lines];
  // put only spikes that are valid into r and c arrays
  for(int i = 1; i < res_lines;i++)
    {
      j=i-1;
      while((j>=0)&(res[i]-res[j]<max_diff))
	{
	  if(clu[i]==clu[j]) // there is a previous spike
	    {
	      r[num_spikes]=res[i];
	      c[num_spikes]=clu[i];
	      num_spikes++;
	      j=0; // to avoid adding a spike twice
	    }
	  j--;
	}
    }
  // copy r and c into res and clu, respectively
  for(int i = 0; i < num_spikes; i++)
    {
      res[i]=r[i];
      clu[i]=c[i];
    }
  delete[] r;
  delete[] c;
  return num_spikes;
}

int keed_random_spikes_as_burst(int* res, int* clu, int res_lines, int num_cells, int res_sampling_rate, double burst_threshold_ms)
{
  // randomly select the same number of spikes for each cells than the number of burst spikes
  int max_diff=(int)(burst_threshold_ms*(double)res_sampling_rate/1000.0);
  spike* all_spikes = new spike[res_lines];
  spike* one_cell_spikes = new spike[res_lines];
  int num_spikes_one_cell=0;
  int num_spikes=0;
  int num_burst_spikes;
  srand((unsigned)time(0));  
  int k;
  for(int i = 0; i <= num_cells;i++)
    {
      num_burst_spikes=0;
      // find how many burst spikes are there
      for(int j = 1; j < res_lines;j++)
	{
	  if(clu[j]==i)
	    {
	      k=j-1;
	      while((k>=0) &(res[j]-res[k]<max_diff))
		{
		  if(clu[j]==clu[k]) 
		    {
		      num_burst_spikes++;
		      k=0; 
		    }
		  k--;
		}
	    }
	}
      // put all the spikes of this cell in spike structure
      // and count the spikes
      num_spikes_one_cell=0;
      for(int j = 0; j < res_lines;j++)
	{
	  if(clu[j]==i)
	    {
	      one_cell_spikes[num_spikes_one_cell].res=res[j];
	      one_cell_spikes[num_spikes_one_cell].clu=clu[j];
	      one_cell_spikes[num_spikes_one_cell].selected=false;
	      one_cell_spikes[num_spikes_one_cell].rand=rand(); // assign a random number
	      num_spikes_one_cell++;
	    }
	}

      // randomly sort the spikes of this cell
      qsort(one_cell_spikes, num_spikes_one_cell, sizeof(one_cell_spikes[0]),cmp_spike_rand);
      //// take the first x spikes of that cell and add them to all_spikes
      for(int j = 0; j < num_burst_spikes; j++)
	{
	  all_spikes[num_spikes]=one_cell_spikes[j];
	  num_spikes++;
	}
    }

  // sort the all_spikes array on res values
  qsort(all_spikes,num_spikes,sizeof(all_spikes[0]),cmp_spike_res);
  // copy back the data to res and clu arrays
  for(int i = 0; i < num_spikes;i++)
    {
      res[i]=all_spikes[i].res;
      clu[i]=all_spikes[i].clu;
    }

  delete[] all_spikes;
  delete[] one_cell_spikes;
  return num_spikes;
}

int jitter_spikes(int* res, int* clu, int res_lines, int res_sampling_rate, double max_jitter_ms)
{
  // add a value to spike time that is between -max_jitter_ms and max_jitter_ms


  // check that all res values are positive (no -1 allowed)
  for(int i = 0; i < res_lines; i++)
    {
      if(res[i]<0)
	{
	  cerr << "jitter_spikes: no res values below -1 are allowed\n";
	  return 1;
	}
    }

  // add jitter to the spikes, making sure no negative res values are allowed
  srand((unsigned)time(0));
  int max_jitter_res=(int)(max_jitter_ms*res_sampling_rate/1000);
  int jitter;
  for(int i = 0; i < res_lines; i++)
    {
      jitter=(rand()%(max_jitter_res*2))-max_jitter_res;
      if(res[i]+jitter<0) // means jitter was negative
	{
	  jitter=sqrt(jitter*jitter); // get a positive jitter
	}
      res[i]=res[i]+jitter;
    }

  // sort the res and clu arrays so that the res values are chronologically organized
  spike* spk;
  spk = new spike[res_lines];
  for(int i = 0; i < res_lines; i++)
    {
      spk[i].res=res[i];
      spk[i].clu=clu[i];
    }
  qsort(spk,res_lines,sizeof(spk[0]),cmp_spike_res);
  for(int i = 0; i < res_lines; i++)
    {
      res[i]=spk[i].res;
      clu[i]=spk[i].clu;
    }
  delete[] spk;

  return 0;
}
