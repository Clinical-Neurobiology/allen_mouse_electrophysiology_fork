/******************************************************
Functions to work with group_data_file_si structure
This structure is used to read from a group a dat files
as though they were just one big dat file.
*******************************************************/
#include <cstdlib>
#include "libelectro.h"
#include <string.h>
#include <fcntl.h> // for the open function
#define MAXFILENAMELENGTH 255
#define MAXNUMBERFILES 100
using namespace std;
int init_group_data_file_si(struct group_data_file_si* gdf, string* file_names,int num_files,int num_channels)
{
  // function to initialize the variable and allocate memory
  int i;
  gdf->num_files=num_files;
  gdf->num_channels=num_channels;
  
  
  // allocate memory for data_file_si structures
  if((gdf->file_group=(data_file_si*)malloc(sizeof(data_file_si)*gdf->num_files))==NULL)
    {
      fprintf(stderr,"init_group_data_file_si(): problem allocating memory for file_group\n");
      return 1;
    }
  // initiate all the individual files
  for (i=0; i < gdf->num_files;i++)
    {
      if((init_data_file_si(&gdf->file_group[i],file_names[i].c_str(), gdf->num_channels))!=0)
	{
	  fprintf(stderr,"init_group_data_file_si(): problem init_data_file_si for %s\n",file_names[i].c_str());
	  return 1;
	}
    }
  // allocate memory for the resofs
  if((gdf->resofs=(long*)malloc(sizeof(long)*gdf->num_files))==NULL)
    {
      fprintf(stderr,"init_group_data_file_si(): problem allocating memory for resofs\n");
      return 1;
    }
  for (i=0; i < gdf->num_files;i++)
    {
      if(i==0)
	{
	  gdf->resofs[i]=gdf->file_group[i].num_samples_in_file;
	}
      else
	{
	  gdf->resofs[i]=gdf->resofs[i-1]+gdf->file_group[i].num_samples_in_file;
	}
    }
  // number channels all files
  gdf->num_samples_all_files=0;
  for (i=0; i < num_files;i++)
    {
      gdf->num_samples_all_files+=gdf->file_group[i].num_samples_in_file;
    }
  //fprintf(stderr,"init_group_data_file_si(): gdf->num_files: %d \n",gdf->num_files);
  //fprintf(stderr,"init_group_data_file_si(): gdf->num_channels: %d \n",gdf->num_channels);
  return 0;
}
int group_data_file_si_get_data_one_channel(struct group_data_file_si * gdf,int channel_no, short int* one_channel, long int start_index, long int end_index)
{
  // function to get the data from one channel, intervals can cover more than one file
  // we do one read operation per file until we get all we need
  short int* ptr;
  int file_index;
  long int num_samples_read, to_read, within_file_start_index,total_needed;
  // check that the index given make sense
  if (start_index<0)
    {
      fprintf(stderr,"group_data_file_si_get_data_one_channel(): start index is smaller than 0: %ld\n",start_index);
      return 1;
    }
  if (end_index<start_index)
    {
      fprintf(stderr,"group_data_file_si_get_data_one_channel(): end index(%ld) is smaller than start index(%ld)\n",end_index,start_index);
      return 1;
    }
  if(end_index>gdf->num_samples_all_files)
    {
      fprintf(stderr,"group_data_file_si_get_data_one_channel(): end index(%ld) is larger than the number of samples allfiles(%ld)\n",end_index,gdf->num_samples_all_files);
      return 1;
    }
  // find the file containing the beginning of data
  file_index=0;
  while(file_index+1<gdf->num_files && start_index>gdf->resofs[file_index]) 
    {file_index++;}


  // get the index at which to start reading operation within the selected file
  if(file_index==0)
    {
      within_file_start_index=start_index;
    }
  else
    {
      within_file_start_index=start_index-gdf->resofs[file_index-1];
    }
  
  // set variables to know when we have enough data
  num_samples_read=0;
  total_needed=end_index-start_index;
  while(num_samples_read<total_needed&&file_index<gdf->num_files)
    {
      to_read=total_needed-num_samples_read;
      
      // if we need more data that what is available in this file, read until the end of this file
      if(to_read > gdf->file_group[file_index].num_samples_in_file-within_file_start_index)
	{
	  to_read=gdf->file_group[file_index].num_samples_in_file-within_file_start_index;
	}
      
      ptr=one_channel+num_samples_read;
      
      //  fprintf(stderr,"reading file %d from %ld to %ld\n",file_index,within_file_start_index,within_file_start_index+to_read);
      
      if((data_file_si_get_data_one_channel(&gdf->file_group[file_index], channel_no, ptr, within_file_start_index, within_file_start_index+to_read))!=0)
	{
	  fprintf(stderr,"group_data_file_si_get_data_one_channel(): error reading from file %d\n",file_index);
	}
      num_samples_read+=to_read;
      within_file_start_index=0;
      file_index++;
    }
  return 0;
}
int clean_group_data_file_si(struct group_data_file_si * gdf)
{
  // function to free allocated memory
  int i;
  // fprintf(stderr,"clean_group_data_file_si()\n");
  for(i=0; i < gdf->num_files;i++)
    {
      clean_data_file_si(&gdf->file_group[i]);
    }
  // free memory
  if(gdf->file_group!=NULL)
    free(gdf->file_group);
  if(gdf->resofs!=NULL)
    free(gdf->resofs);
  return 0;
}
