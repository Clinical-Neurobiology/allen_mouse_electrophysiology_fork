/**************************************************************
Copyright (C) 2013 Patrick Latuske

program to convert the binary files form intan to a dat file

See intan website for data format

Arg: intan_file_name dat_file_name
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
  int num_arg_needed=2;
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  int opt; // to get the option
  while((opt=getopt(argc, argv, "")) != -1)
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
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << prog_name << " needs " << num_arg_needed << " arguments\n"
	   << "example: " << prog_name 
	   << " intan_file_name dat_file_name\n";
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
  string intan_file_name= argv[optind];
  string dat_file_name= argv[optind+1];


  //////////////////////////
  /// open the intan file //
  //////////////////////////
  ifstream intan_file;
  off_t intan_file_size; // off_t supports files > than 2 Gb
  unsigned int magic_number;
  float sampling_rate;
  unsigned int slength;
  short int number_temperature_sensors;
  short int number_signal_groups;

  intan_file.open(intan_file_name.c_str(), std::ios::in | std::ios::binary);
   if (intan_file.fail())
     {
      cerr << prog_name << ": Unable to open " << intan_file_name << '\n';
      return(1);
    }
   // get the size of the intan file
  intan_file.seekg(0, ios::end);
  intan_file_size = intan_file.tellg();
  intan_file.seekg(0,ios::beg);
  if (intan_file.fail())
    {
      cerr << prog_name << ": Unable to get size of " << intan_file_name << '\n';
      return(1);
    }
  cout << "file size:" << intan_file_size << '\n';
  ////////////////////////////////
  // start to read the header ///
  ///////////////////////////////
  // read the magic number uint32, should always be 0xC6912702
  intan_file.read((char*)&magic_number, sizeof(unsigned int));
  if (intan_file.fail())
    {
      cerr << prog_name << ": Unable to read magic number in " << intan_file_name << '\n';
      return(1);
    }
  if(magic_number!=3331401474)
    {
      cerr << prog_name << ": Magic number in header should be 3331401474 but is " << magic_number << '\n';
      return(1);
    }

  // move forward to sampling rate
  intan_file.seekg(8);

  // read sampling rate
  intan_file.read((char*)&sampling_rate, sizeof(float));
  if (intan_file.fail())
    {
      cerr << prog_name << ": Unable to read sampling rate in " << intan_file_name << '\n';
      return(1);
    }
  if(sampling_rate <=0 || sampling_rate > 30000)
    {
      cerr << prog_name << ": sampling rate should be larger than 0 and max 30000 but it is " << sampling_rate << "\n";
      return(1);
    }
  cout << "sampling rate:" << sampling_rate << '\n';

  // move forward to Qstring Note1
  intan_file.seekg(48);
  intan_file.read((char*)&slength, sizeof(unsigned int));
  if (intan_file.fail())
    {
      cerr << prog_name << ": Unable to read Qstring length in " << intan_file_name << '\n';
      return(1);
    }
  intan_file.seekg(intan_file.tellg()+slength/2); // move to beginning of next Qstring
  // read Qstring Note2
  intan_file.read((char*)&slength, sizeof(unsigned int));
  if(intan_file.fail())
    {
      cerr << prog_name << ": Unable to read Qstring length in " << intan_file_name << '\n';
      return(1);
    }
  intan_file.seekg(intan_file.tellg()+slength/2); // move to beginning of next Qstring
  // read Qstring Note3
  intan_file.read((char*)&slength, sizeof(unsigned int));
  if(intan_file.fail())
    {
      cerr << prog_name << ": Unable to read Qstring length in " << intan_file_name << '\n';
      return(1);
    }
  
  // jump the temperature sensor
  intan_file.read((char*)&number_temperature_sensors, sizeof(short int));
  if(intan_file.fail())
    {
      cerr << prog_name << ": Unable to read number of temperature sensors in " << intan_file_name << '\n';
      return(1);
    }
  cout << "Number of temperature sensors:" << number_temperature_sensors << '\n';

  // read number of signal groups
  intan_file.read((char*)&number_signal_groups, sizeof(short int));
  if(intan_file.fail())
    {
      cerr << prog_name << ": Unable to read number of signal groups in " << intan_file_name << '\n';
      return(1);
    }
  
  cout << "Number of signal groups:" <<  number_signal_groups << '\n';
  if(number_signal_groups<=0)
    {
      cerr << prog_name << ": Number of signal groups is <= 0\n";
      return(1);
    }
  if(number_signal_groups>6)
    {
      cerr << prog_name << ": Number of signal groups is > 6\n";
      return(1);
    }

  // arrays to get data for each of the signal groups, 6 is the maximum we can have
  string signal_group_names[6];
  string signal_group_prefix[6];
  short int signal_group_enabled[6];
  short int signal_group_number_channels[6];
  short int signal_group_number_amplifier_channels[6];
  // 2d arrays for each channel of each signal group, max channels is 36
  string custom_channel_names[6][36];
  string native_channel_names[6][36];
  short int native_channel_order[6][36];
  short int custom_channel_order[6][36];
  short int signal_type[6][36];
  short int signal_enabled[6][36];
  // 2d arrays for each channel of each signal group, I don't care about them
  short int cc[6][36];
  short int bs[6][36];
  short int ssvtm[6][36];
  short int ssvt[6][36];
  short int ssdtc[6][36];
  short int ssdep[6][36];
  float eim[6][36];
  float eip[6][36];
  // variable to convert Qstring to c++ string
  char achar;
  

  /////////////////////////////////////
  //// loop for all signal group /////
  ///////////////////////////////////
  for (int i = 0; i < number_signal_groups; i++)
    {  
      cout << "getting data for signal group " << i << '\n';
      // read the signal group name
      intan_file.read((char*)&slength, sizeof(unsigned int));
      if(intan_file.fail())
	{
	  cerr << prog_name << ": Unable to read Qstring length in " << intan_file_name << '\n';
	  return(1);
	}
      for(int j = 0; j < slength/2; j++)
	{
	  intan_file.read(&achar,2);
	  signal_group_names[i].append(&achar);
	}
      cout << signal_group_names[i] << '\n';

      // read the signal group prefix
      intan_file.read((char*)&slength, sizeof(unsigned int));
      if(intan_file.fail())
	{
	  cerr << prog_name << ": Unable to read Qstring length in " << intan_file_name << '\n';
	  return(1);
	}
      for(int j = 0; j < slength/2; j++)
	{
	  intan_file.read(&achar,2);
	  signal_group_prefix[i].append(&achar);
	}
      cout << signal_group_prefix[i] << '\n';

      // get whether the signal group is enabled==1 or disabled==0
      intan_file.read((char*)&signal_group_enabled[i],sizeof(short int));
      cout << "signal group enable: " << signal_group_enabled[i] <<  '\n';
      
      // read the number of channels in signal group
      intan_file.read((char*)&signal_group_number_channels[i],sizeof(short int));
      cout << "signal group number channels: " << signal_group_number_channels[i] <<  '\n';

      // read the number of amplifier channels in signal group
      intan_file.read((char*)&signal_group_number_amplifier_channels[i],sizeof(short int));
      cout << "signal group number amplifier channels: " << signal_group_number_amplifier_channels[i] <<  '\n';
      
      if(intan_file.fail())
	{
	  cerr << prog_name << ": Unable to read the number of amplifier channels in signal group in " << intan_file_name << '\n';
	  return(1);
	}

      if (signal_group_enabled[i]==1&&signal_group_number_channels[i]>0)
	{
	  for(int j = 0; j < signal_group_number_channels[i]; j++)
	    {
	      cout << "get data for " << signal_group_names[i] << " " << j << '\n';
	      // read the custom channel name
	      intan_file.read((char*)&slength, sizeof(unsigned int));
	      if(intan_file.fail())
		{
		  cerr << prog_name << ": Unable to read Qstring length in " << intan_file_name << '\n';
		  return(1);
		}
	      for(int j = 0; j < slength/2; j++)
		{
		  intan_file.read(&achar,2);
		  custom_channel_names[i][j].append(&achar);
		}
	      cout << "custom channel name: " << custom_channel_names[i][j] << '\n';

	      // read the native channel name
	      intan_file.read((char*)&slength, sizeof(unsigned int));
	      if(intan_file.fail())
		{
		  cerr << prog_name << ": Unable to read Qstring length in " << intan_file_name << '\n';
		  return(1);
		}
	      for(int j = 0; j < slength/2; j++)
		{
		  intan_file.read(&achar,2);
		  native_channel_names[i][j].append(&achar);
		}
	      cout << "native channel name: " << native_channel_names[i][j] << '\n';

	      // read native order
	      intan_file.read((char*)&native_channel_order[i][j],sizeof(short int));
	      cout << "native channel order: " << native_channel_order[i][j] <<  '\n';

	      // read custom order
	      intan_file.read((char*)&custom_channel_order[i][j],sizeof(short int));
	      cout << "custom channel order: " << custom_channel_order[i][j] <<  '\n';

	      // read signal type
	      intan_file.read((char*)&signal_type[i][j],sizeof(short int));
	      cout << "signal type: " << signal_type[i][j] <<  '\n';

	      // read channel enabled
	      intan_file.read((char*)&signal_enabled[i][j],sizeof(short int));
	      cout << "signal enabled: " << signal_enabled[i][j] <<  '\n';


	      intan_file.read((char*)&cc[i][j],sizeof(short int));
	      cout << "chip channel: " << cc[i][j] <<  '\n';

	      intan_file.read((char*)&bs[i][j],sizeof(short int));
	      cout << "board stream: " << bs[i][j] <<  '\n';

	      intan_file.read((char*)&ssvtm[i][j],sizeof(short int));
	      cout << "ssvtm: " << ssvtm[i][j] <<  '\n';

	      intan_file.read((char*)&ssvt[i][j],sizeof(short int));
	      cout << "ssvt: " << ssvt[i][j] <<  '\n';

	      intan_file.read((char*)&ssdtc[i][j],sizeof(short int));
	      cout << "ssdtc: " << ssdtc[i][j] <<  '\n';

	      intan_file.read((char*)&ssdep[i][j],sizeof(short int));
	      cout << "ssdep: " << ssdep[i][j] <<  '\n';

	      intan_file.read((char*)&eim[i][j],sizeof(float));
	      cout << "eim: " << eim[i][j] <<  '\n';
	      
	      intan_file.read((char*)&eip[i][j],sizeof(float));
	      cout << "eip: " << eip[i][j] <<  '\n';
	    }
	}
    } 

  // now we are at the beginning of the Rhd2000DataBlock
  

  


  return (0);
  
 //  const int intan_num_channels_per_packet = 64;
 //  const int intan_num_samples_per_packet = 3;
 //  const int tracking_when_not_0 = 30000;  
 //  int num_packets_per_read_operation=1000; // larger than that it crashes
 //  int intan_packet_size;

 //  // structure to read the intan data
 //  struct intan_packet {
 //    // header
 //    char ID[4]; //4 bytes ID, in char is "ADU1" or "ADU2"
 //    int packet_number;//// 4 bytes packet number, 
 //    short int digital_input; //2 bytes for the synchr signal
 //    char sync_inputs[2]; // 2 bytes for sync inputs
 //    char position_data[20]; // 20 bytes of position data if intan tracking works
 //    // data
 //    short int data[intan_num_channels_per_packet*intan_num_samples_per_packet];
 //    // padding at the end
 //    char padding[16];
 //  } a_packet [num_packets_per_read_operation];
  
 //  intan_packet_size=sizeof(intan_packet);
 //  // to remap the channel because the order is swapped in intan file
 //  int remap[64]={
 //    32,33,34,35, 36,37,38,39, 0,1,2,3, 4,5,6,7,
 //    40,41,42,43, 44,45,46,47, 8,9,10,11, 12,13,14,15,
 //    48,49,50,51, 52,53,54,55, 16,17,18,19, 20,21,22,23,
 //    56,57,58,59, 60,61,62,63, 24,25,26,27, 28,29,30,31};
  
 //  // variable to perform the read/write file operations 
 //  int read_size_bytes = intan_packet_size * num_packets_per_read_operation;
 //  int print_size_per_packet_byte = (channel_lines+1) * intan_num_samples_per_packet * sizeof(short int); // +1 is for the tracking signal
 //  int print_size_bytes = print_size_per_packet_byte * num_packets_per_read_operation;
 //  off_t intan_file_size; // off_t supports files > than 2 Gb
 //  int num_packets_in_file;
 //  int num_full_read_operations;
 //  int num_of_remaining_packets;
 //  ifstream intan_file;
 //  ofstream dat_file;
 //  short int* dat_data; // to store the data for dat file
 //  long int predicted_dat_file_size;
 //  int dat_index;
 //  int intan_data_index;
 //  if (channel_lines > intan_num_channels_per_packet || channel_lines < 1)
 //    {
 //      cerr << prog_name << ": number of channels should be from 1 to " 
 // 	   <<  intan_num_channels_per_packet << " but was " << channel_lines << "\n";
 //      return(1);
 //    }
 //  for (int i = 0; i < channel_lines; i++)
 //    {
 //      if (channel[i]< 0|| channel[i] >= intan_num_channels_per_packet)
 // 	{
 // 	  cerr << "there is a channel out of range\n" << channel[i] << '\n'
 // 	       << "should be between 0 and 63\n"
 // 	       << prog_name << '\n';
 // 	  return 1;
 // 	}
 //    }
 //  if (channel_lines > intan_num_channels_per_packet)
 //    {
 //      cerr << "You are printing twice the same channel in the data file.\n";
 //      cerr << "Check " << channel_file_name << " file\n";
 //      cerr << prog_name << '\n';
 //    }
 //  if (with_c_opt)
 //    {
 //      if(number_samples_to_keep%intan_num_samples_per_packet!=0)
 // 	{
 // 	  cerr << prog_name <<": number_samples_to_keep should be a multiple of " << intan_num_samples_per_packet << ".\n";
 // 	  return 1;
 // 	}
 //    }



 //  // open intan file
 //  intan_file.open(intan_file_name.c_str(), std::ios::in | std::ios::binary);
 //  if (intan_file.fail())
 //    {
 //      cerr << prog_name << ": Unable to open " << intan_file_name << '\n';
 //      return(1);
 //    }
 //  // get the size of the intan file
 //  intan_file.seekg(0, ios::end);
 //  intan_file_size = intan_file.tellg();
 //  intan_file.seekg(0,ios::beg);
 //  // check that size of file is a multiple of packet size
 //  if(with_c_opt==0) // do not check if the -c option is used
 //    {
 //      if (intan_file_size%intan_packet_size != 0)
 // 	{
 // 	  cerr << prog_name << ": The file size " << intan_file_size << " can't be divided by/n"
 // 	       << "the packet size " << intan_packet_size << '\n';
 // 	  return(1);
 // 	}
 //    }
 //  // get the number of packets in file
 //  num_packets_in_file = intan_file_size/intan_packet_size;

 //  // with the -c opt, the num_packets_in_file should be adjusted so that we only read what is needed
 //  if (with_c_opt)
 //    {
 //      if (num_packets_in_file*intan_num_samples_per_packet<number_samples_to_keep)
 // 	{
 // 	  cerr << prog_name << ": The number of samples you want is more than what is in the original file\n";
 // 	  return 1; 
 // 	}
 //      num_packets_in_file=number_samples_to_keep/intan_num_samples_per_packet;
 //    }


 //  num_full_read_operations = num_packets_in_file/num_packets_per_read_operation;
 //  num_of_remaining_packets = num_packets_in_file%num_packets_per_read_operation;
 //  predicted_dat_file_size= num_packets_in_file*(channel_lines+1)*intan_num_samples_per_packet*sizeof(short int);
 //  /// open the output file
 //  dat_file.open(dat_file_name.c_str(), std::ios::out | std::ios::binary);
 //  if (dat_file.fail())
 //    {
 //      cerr << prog_name << ": Unable to open " << dat_file_name << '\n';
 //      return(1);
 //    }
  
 //  /// allocate the memory for reading and writing
 //  dat_data = new short int [print_size_bytes/sizeof(short int)];
  
 //  int i,j,k,m; // variables for looping
 //  for (i = 0; i <= num_full_read_operations; i++)
 //    {
 //      if (i==num_full_read_operations)
 // 	{
 // 	  // to read the last block, adjust size of reading and writing
 // 	  read_size_bytes = intan_packet_size*num_of_remaining_packets;
 // 	  print_size_bytes = print_size_per_packet_byte*num_of_remaining_packets;
 // 	}
 //      intan_file.read((char*)a_packet,read_size_bytes);
 //      for (j = 0; j < num_packets_per_read_operation; j++)
 // 	{
 // 	  for (k = 0; k < intan_num_samples_per_packet; k++)
 // 	    {
 // 	      for (m = 0; m < channel_lines; m++)
 // 		{
 // 		  dat_index = (j*intan_num_samples_per_packet*(channel_lines+1))+(k*(channel_lines+1))+ m;
 // 		  intan_data_index = intan_num_channels_per_packet*k + remap[channel[m]];
 // 		  dat_data[dat_index]=a_packet[j].data[intan_data_index]+1; // plus 1 is for regaamc8 
 // 		}
 // 	    }
 // 	  // store the digital input information for the position tracking synchro signal (last channel of dat file)
 // 	  for (k = 0; k < intan_num_samples_per_packet; k++)
 // 	    {
 // 	      dat_index=(j*intan_num_samples_per_packet*(channel_lines+1))+(k*(channel_lines+1))+ channel_lines;
 // 	      if (a_packet[j].digital_input==0)
 // 		{
 // 		  dat_data[dat_index]=a_packet[j].digital_input;
 // 		}
 // 	      else
 // 		{
 // 		  dat_data[dat_index]=tracking_when_not_0;
 // 		}
 // 	    } 
 // 	}
 //      dat_file.write((char*)dat_data, print_size_bytes);
 //    }
 //  intan_file.close();
 //  dat_file.close();
 //  delete [] channel;
 //  delete [] dat_data;
}
