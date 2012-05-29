/**************************************************************
Copyright (C) 2010 Kevin Allen

program to convert the binary files form Axona to a dat file

Axona data files always have 64 channels. Only keeps the channels 
that are needed. List of channels needed are given in a file, one per line 

modified from Axona2dat, John Huxter, 2008

Notes: Tested against Axona2dat (when last arg is 64) and the output compared with "diff"
       The variable that holds the file size is of off_t type, for > 2Gb file support
       
       compile with g++ on Fedora 
       compile with g++ on Windows (in Cygwin environment)

       An additional channel will be added after the needed channels. It contains the value 0 if the 2 bytes of digital input from Axona system are 0. If not another value is saved. see
       variable tracking_when_not_0
       pinout: 32 is the ground and 1 - 12 are inputs
  
The -c option was introduced 20.07.2011 to deal with problem during recording. The computer hangs after 15 min of recording
The -c option modifies 2 things, first there will be no check that the .bin file size. Second, it will only put in the .dat file the a certain number of samples
from the beginning of recording.


Arg: axona_file_name output_file_name channel_file_for_ouput
Compile:g++ -Wall -g -D_FILE_OFFSET_BITS=64 -o axona2dat axona2dat.cpp ../../lib/libelectro.a
Author: Kevin Allen, 
Date: 28 jan 2009
****************************************************************/
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h> // gnu c library
#include "libelectro.h"
#include "../../config.h"
using namespace std;
int main (int argc, char *argv[]) 
{
  bool with_c_opt= false;
  int num_arg_needed=3;
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  int number_samples_to_keep;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "c:")) != -1)
    {
      switch (opt)
	{
	case  'c':
	  {
	    with_c_opt=true;
	    number_samples_to_keep=atoi(optarg);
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
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << prog_name << " needs " << num_arg_needed << " arguments\n"
	   << "example: " << prog_name 
	   << " input_file output_file file_channels\n"
	   << "In file_channels, the channel index starts at 0.\n"
	   << "The .dat file will have one more channel with the synchro data\n";
      cerr << "option -c: give the number of samples you want to get in the dat file\n";
      cerr << "You gave argument\n";
      
      for (int i = 0; i < argc; i++)
	{
	  cerr << i+1 << " " << argv[i] << '\n';
	}
      return(1);
    }
  
  /////////////////////////////////////////////
  ///////////////////////////////////////////
  // variables from arguments
  string axona_file_name= argv[optind];
  string dat_file_name= argv[optind+1];
  string channel_file_name=argv[optind+2];
  int * channel;
  int channel_lines;


 // store the list of channels needed in array
  if(! file_length(prog_name,channel_file_name, channel_lines))
    {
      return 1;
    }
  channel = new int [channel_lines];
  if(! read_one_column_file(prog_name, channel_file_name, channel, channel_lines))
    {
      delete[] channel;
      return 1;
    }
  const int axona_num_channels_per_packet = 64;
  const int axona_num_samples_per_packet = 3;
  const int tracking_when_not_0 = 30000;  
  int num_packets_per_read_operation=1000; // larger than that it crashes
  int axona_packet_size;

  // structure to read the axona data
  struct axona_packet {
    // header
    char ID[4]; //4 bytes ID, in char is "ADU1" or "ADU2"
    int packet_number;//// 4 bytes packet number, 
    short int digital_input; //2 bytes for the synchr signal
    char sync_inputs[2]; // 2 bytes for sync inputs
    char position_data[20]; // 20 bytes of position data if axona tracking works
    // data
    short int data[axona_num_channels_per_packet*axona_num_samples_per_packet];
    // padding at the end
    char padding[16];
  } a_packet [num_packets_per_read_operation];
  
  axona_packet_size=sizeof(axona_packet);
  // to remap the channel because the order is swapped in axona file
  int remap[64]={
    32,33,34,35, 36,37,38,39, 0,1,2,3, 4,5,6,7,
    40,41,42,43, 44,45,46,47, 8,9,10,11, 12,13,14,15,
    48,49,50,51, 52,53,54,55, 16,17,18,19, 20,21,22,23,
    56,57,58,59, 60,61,62,63, 24,25,26,27, 28,29,30,31};
  
  // variable to perform the read/write file operations 
  int read_size_bytes = axona_packet_size * num_packets_per_read_operation;
  int print_size_per_packet_byte = (channel_lines+1) * axona_num_samples_per_packet * sizeof(short int); // +1 is for the tracking signal
  int print_size_bytes = print_size_per_packet_byte * num_packets_per_read_operation;
  off_t axona_file_size; // off_t supports files > than 2 Gb
  int num_packets_in_file;
  int num_full_read_operations;
  int num_of_remaining_packets;
  ifstream axona_file;
  ofstream dat_file;
  short int* dat_data; // to store the data for dat file
  long int predicted_dat_file_size;
  int dat_index;
  int axona_data_index;
  if (channel_lines > axona_num_channels_per_packet || channel_lines < 1)
    {
      cerr << prog_name << ": number of channels should be from 1 to " 
	   <<  axona_num_channels_per_packet << " but was " << channel_lines << "\n";
      return(1);
    }
  for (int i = 0; i < channel_lines; i++)
    {
      if (channel[i]< 0|| channel[i] >= axona_num_channels_per_packet)
	{
	  cerr << "there is a channel out of range\n" << channel[i] << '\n'
	       << "should be between 0 and 63\n"
	       << prog_name << '\n';
	  return 1;
	}
    }
  if (channel_lines > axona_num_channels_per_packet)
    {
      cerr << "You are printing twice the same channel in the data file.\n";
      cerr << "Check " << channel_file_name << " file\n";
      cerr << prog_name << '\n';
    }
  if (with_c_opt)
    {
      if(number_samples_to_keep%axona_num_samples_per_packet!=0)
	{
	  cerr << prog_name <<": number_samples_to_keep should be a multiple of " << axona_num_samples_per_packet << ".\n";
	  return 1;
	}
    }



  // open axona file
  axona_file.open(axona_file_name.c_str(), std::ios::in | std::ios::binary);
  if (axona_file.fail())
    {
      cerr << prog_name << ": Unable to open " << axona_file_name << '\n';
      return(1);
    }
  // get the size of the axona file
  axona_file.seekg(0, ios::end);
  axona_file_size = axona_file.tellg();
  axona_file.seekg(0,ios::beg);
  // check that size of file is a multiple of packet size
  if(with_c_opt==0) // do not check if the -c option is used
    {
      if (axona_file_size%axona_packet_size != 0)
	{
	  cerr << prog_name << ": The file size " << axona_file_size << " can't be divided by/n"
	       << "the packet size " << axona_packet_size << '\n';
	  return(1);
	}
    }
  // get the number of packets in file
  num_packets_in_file = axona_file_size/axona_packet_size;

  // with the -c opt, the num_packets_in_file should be adjusted so that we only read what is needed
  if (with_c_opt)
    {
      if (num_packets_in_file*axona_num_samples_per_packet<number_samples_to_keep)
	{
	  cerr << prog_name << ": The number of samples you want is more than what is in the original file\n";
	  return 1; 
	}
      num_packets_in_file=number_samples_to_keep/axona_num_samples_per_packet;
    }


  num_full_read_operations = num_packets_in_file/num_packets_per_read_operation;
  num_of_remaining_packets = num_packets_in_file%num_packets_per_read_operation;
  predicted_dat_file_size= num_packets_in_file*(channel_lines+1)*axona_num_samples_per_packet*sizeof(short int);
  /// open the output file
  dat_file.open(dat_file_name.c_str(), std::ios::out | std::ios::binary);
  if (dat_file.fail())
    {
      cerr << prog_name << ": Unable to open " << dat_file_name << '\n';
      return(1);
    }
  
  /// allocate the memory for reading and writing
  dat_data = new short int [print_size_bytes/sizeof(short int)];
  
  int i,j,k,m; // variables for looping
  for (i = 0; i <= num_full_read_operations; i++)
    {
      if (i==num_full_read_operations)
	{
	  // to read the last block, adjust size of reading and writing
	  read_size_bytes = axona_packet_size*num_of_remaining_packets;
	  print_size_bytes = print_size_per_packet_byte*num_of_remaining_packets;
	}
      axona_file.read((char*)a_packet,read_size_bytes);
      for (j = 0; j < num_packets_per_read_operation; j++)
	{
	  for (k = 0; k < axona_num_samples_per_packet; k++)
	    {
	      for (m = 0; m < channel_lines; m++)
		{
		  dat_index = (j*axona_num_samples_per_packet*(channel_lines+1))+(k*(channel_lines+1))+ m;
		  axona_data_index = axona_num_channels_per_packet*k + remap[channel[m]];
		  dat_data[dat_index]=a_packet[j].data[axona_data_index]+1; // plus 1 is for regaamc8 
		}
	    }
	  // store the digital input information for the position tracking synchro signal (last channel of dat file)
	  for (k = 0; k < axona_num_samples_per_packet; k++)
	    {
	      dat_index=(j*axona_num_samples_per_packet*(channel_lines+1))+(k*(channel_lines+1))+ channel_lines;
	      if (a_packet[j].digital_input==0)
		{
		  dat_data[dat_index]=a_packet[j].digital_input;
		}
	      else
		{
		  dat_data[dat_index]=tracking_when_not_0;
		}
	    } 
	}
      dat_file.write((char*)dat_data, print_size_bytes);
    }
  axona_file.close();
  dat_file.close();
  delete [] channel;
  delete [] dat_data;
}
