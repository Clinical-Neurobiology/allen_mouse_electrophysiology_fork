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
  ofstream dat_file;
  unsigned int magic_number;
  float sampling_rate;
  off_t slength;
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
	      for(int k = 0; k < slength/2; k++)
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
	      for(int k = 0; k < slength/2; k++)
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


  off_t intan_header_size = intan_file.tellg();

  // get the number of channels for all the different types
  //0 == amplifier channel
  //1 == auxiliary input channel
  //2 == supply voltage channel
  //3 == usb board adc input channel
  //4 == usb digital input channel
  int number_amplifier_channels=0;
  int number_auxiliary_input_channels=0;
  int number_supply_voltage_channels=0;
  int number_usb_board_adc_input_channels=0;
  int number_usb_digital_input_channels=0;
  int total_number_channels_in_dat_file=0;
  int usb_digital_input_enabled[16];
  for (int i = 0; i < number_signal_groups; i++)
    {
      for(int j = 0; j < signal_group_number_channels[i]; j++)
	{
	  if(signal_enabled[i][j]==1)
	    {
	      if(signal_type[i][j]==0)number_amplifier_channels++;
	      if(signal_type[i][j]==1)number_auxiliary_input_channels++;
	      if(signal_type[i][j]==2)number_supply_voltage_channels++;
	      if(signal_type[i][j]==3)number_usb_board_adc_input_channels++;
	      if(signal_type[i][j]==4)
		{
		  usb_digital_input_enabled[number_usb_digital_input_channels]=native_channel_order[i][j];
		  number_usb_digital_input_channels++;
		  
		}
	    }
	}
    }
  total_number_channels_in_dat_file=number_amplifier_channels+number_usb_digital_input_channels;
  
  cout << "number amplifier channels: " << number_amplifier_channels << '\n';
  cout << "number auxiliary input channels: " << number_auxiliary_input_channels << '\n';
  cout << "number supply voltage channels: " << number_supply_voltage_channels << '\n';
  cout << "number usb board adc input channels: " << number_usb_board_adc_input_channels << '\n';
  cout << "number usb digital_input_channels: " << number_usb_digital_input_channels << '\n';
  cout << "number of temperature sensors: " << number_temperature_sensors << '\n';
  cout << "total number of channels in dat file: " << total_number_channels_in_dat_file << '\n';

  int intan_num_samples_amplifier_per_packet=60;
  int intan_num_samples_auxiliary_input_per_packet=15;
  
  int* time_stamps = new int [intan_num_samples_amplifier_per_packet];
  short unsigned int* electrode_voltage = new short unsigned int [intan_num_samples_amplifier_per_packet*number_amplifier_channels];
  short unsigned int* auxiliary_input_voltage  = new short unsigned int[intan_num_samples_auxiliary_input_per_packet*number_auxiliary_input_channels];
  short unsigned int* supply_voltage = new short unsigned int[number_supply_voltage_channels];
  short int* temperature_sensor_reading = new short int[number_temperature_sensors];
  short unsigned int* board_adc_input_voltage = new short unsigned int[intan_num_samples_amplifier_per_packet*number_usb_board_adc_input_channels];
  short unsigned int* board_digital_input_voltage = new short unsigned int[intan_num_samples_amplifier_per_packet];
  short int* data_out = new short int[intan_num_samples_amplifier_per_packet*total_number_channels_in_dat_file];

  int data_block_size = intan_num_samples_amplifier_per_packet * sizeof(int) +
    intan_num_samples_amplifier_per_packet*number_amplifier_channels * sizeof(short unsigned int) +
    intan_num_samples_auxiliary_input_per_packet*number_auxiliary_input_channels * sizeof(short unsigned int) +
    number_supply_voltage_channels * sizeof(short unsigned int) +
    number_temperature_sensors * sizeof(short int) +
    intan_num_samples_amplifier_per_packet*number_usb_board_adc_input_channels * sizeof(short unsigned int);
  if(number_usb_digital_input_channels>0)// add digital input, 60*4 or not depending on whether there is at least one enabled channel
    data_block_size=data_block_size + intan_num_samples_amplifier_per_packet*sizeof(short unsigned int);

  off_t intan_data_size = intan_file_size - intan_header_size;
  int number_data_blocks_in_file = intan_data_size/data_block_size;

  if(intan_data_size % data_block_size!=0)
    {
      cerr << prog_name << ": the intan data size can't be divided by data block size\n";
      delete[] time_stamps; 
      delete[] electrode_voltage; 
      delete[] auxiliary_input_voltage; 
      delete[] supply_voltage; 
      delete[] temperature_sensor_reading; 
      delete[] board_adc_input_voltage; 
      delete[] board_digital_input_voltage; 
      delete[] data_out;
      return(1);
    }
  cout << "header size: " << intan_header_size << '\n';
  cout << "data block size: " << data_block_size << '\n';
  cout << "data size: " << intan_data_size << '\n';
  cout << "number of data blocks in file: " << number_data_blocks_in_file << '\n';
  cout << "recording time: " << number_data_blocks_in_file * intan_num_samples_amplifier_per_packet / sampling_rate << " sec\n";

  // open the dat file to store the data
  dat_file.open(dat_file_name.c_str(), std::ios::out | std::ios::binary);
  if (dat_file.fail())
    {
      cerr << prog_name << ": Unable to open " << dat_file_name << '\n';
      return(1);
    }
  
  for (int i = 0; i < number_data_blocks_in_file ; i++)
    {
      //      cout << "block " << i << '\n';
      intan_file.read((char*)time_stamps,sizeof(int)*intan_num_samples_amplifier_per_packet);
      intan_file.read((char*)electrode_voltage,sizeof(short unsigned int)*intan_num_samples_amplifier_per_packet*number_amplifier_channels);
      intan_file.read((char*)auxiliary_input_voltage,sizeof(short unsigned int)*intan_num_samples_auxiliary_input_per_packet*number_auxiliary_input_channels);
      intan_file.read((char*)supply_voltage,sizeof(short unsigned int)*number_supply_voltage_channels);
      intan_file.read((char*)temperature_sensor_reading,sizeof(short unsigned int)*number_temperature_sensors);
      intan_file.read((char*)board_adc_input_voltage,sizeof(short unsigned int)*intan_num_samples_amplifier_per_packet*number_usb_board_adc_input_channels);
      if(number_usb_digital_input_channels>0)
	{
	  intan_file.read((char*)board_digital_input_voltage,sizeof(short unsigned int)*intan_num_samples_amplifier_per_packet);
	}
      
      if(intan_file.fail())
	{
	  cerr << prog_name << ": problem reading the data from " << intan_file_name << '\n';
	  return(1);
	}
      
      
      // transpose the data from intan to dat format
      for (int j=0; j < intan_num_samples_amplifier_per_packet; j++)
	for (int k=0; k < total_number_channels_in_dat_file;k++)
	  {
	    if(k<number_amplifier_channels)
	      {    
		data_out[total_number_channels_in_dat_file*j+k]=electrode_voltage[intan_num_samples_amplifier_per_packet*k+j]-32768; // time_stamps[j];
	      }
	    else
	      {
		// do bitwise operation to get whether a givent channel was 0 or 1
		data_out[total_number_channels_in_dat_file*j+k]= 
		  board_digital_input_voltage[intan_num_samples_amplifier_per_packet*(k-number_amplifier_channels)+j] &  
		  1<< usb_digital_input_enabled[k-number_amplifier_channels];
		if(data_out[total_number_channels_in_dat_file*j+k]==1)
		  {
		    data_out[total_number_channels_in_dat_file*j+k]=30000;
		  }
	      }
	  }
      dat_file.write((char*)data_out,sizeof(short int)* intan_num_samples_amplifier_per_packet*total_number_channels_in_dat_file);
    }

  intan_file.close();
  dat_file.close();
  delete[] time_stamps; 
  delete[] electrode_voltage; 
  delete[] auxiliary_input_voltage; 
  delete[] supply_voltage; 
  delete[] temperature_sensor_reading; 
  delete[] board_adc_input_voltage; 
  delete[] board_digital_input_voltage; 
  delete[] data_out;
  return (0);
}
