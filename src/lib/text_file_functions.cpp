/*****************************************************************
Definitions of functions to do text file operations
******************************************************************/
#include <string>
#include <iostream>
#include <fstream>
#include "libelectro.h"
using namespace std;
int num_columns(string line)
{
  /* returns the number of column (space seperated) in the string*/
  int column=1;
  int len=line.length()-1;// don't do the last character
  bool previous_was_space=true;
  for (int i = 0; i < len; i++)
    {
      if (line.at(i) == ' ' || line.at(i) == '\t')
	{
	  if (previous_was_space==false)
	    {column++;
	    }
	  previous_was_space=true;
	}
      else
	{
	  previous_was_space=false;
	}
    }
  return column;
}
int num_columns(ifstream &file)
{
  /* returns the number of columns in the next line in the file

     warning: external program should use file_num_columns(string prog_name, string file_name, int& num_col)
   */
  string line;
  getline(file,line); // read a line
  file.seekg(0,ios::beg); // replace the file pointer at beginning of file
  return num_columns(line); // call the function that works on string
}
bool file_length(string prog_name, string file_name, int& num_lines)
{
  /* get the number of lines
     returns true if file operations are ok */
  ifstream file; 
  string line;
  num_lines=0;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  while(getline(file,line) != NULL)
    {num_lines++;}
  file.close();
  if (num_lines == 0)
    {
      cerr << prog_name << ": number of lines in " << file_name << " is 0\n" ;
      return false;
    }
  return true;
}

bool file_num_columns(string prog_name, string file_name, int& num_col)
{
  /* gets the number of columns in the first line of the file */
  ifstream file;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  num_col=num_columns(file);
  return true;
}
bool read_fisrt_value(string prog_name, string file_name, int& value)
{
  ifstream file; 
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  file >> value;
  file.close();
  return true; 
}
bool read_one_column_file(string prog_name, string file_name,int* data, int num_lines)
{ 
  /* put the values of a one column file into an array */
  ifstream file; 
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has only 1 column
  if (num_columns(file) != 1)
    {
      cerr << prog_name << ": "  << file_name  << " should have 1 column\n";
      file.close();
      return false;
    }
  // read the data
  for(int i = 0; i < num_lines; i++)
    {
      file >> data[i];
    }
  file.close();
  return true; 
}

bool read_one_column_file(string prog_name, string file_name,string* data, int num_lines)
{ 
  /* put the values of a one column file into an array */
  
  ifstream file;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has only 1 column
  if (num_columns(file) != 1)
    {
      cerr << prog_name << ": "  << file_name  << " should have 1 column\n";
      file.close();
      return false;
    }
  // read the data
  for(int i = 0; i < num_lines; i++)
    {
      file >> data[i];
    }
  file.close();
  return true; 
}
bool read_one_column_file(string prog_name, string file_name,double* data, int num_lines)
{ 
  /* put the values of a one column file into an array */
  ifstream file; 
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has only 1 column
  if (num_columns(file) != 1)
    {
      cerr << prog_name << ": "  << file_name  << " should have 1 column\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data[i];
    }
  file.close();
  return true; 
}
bool read_two_columns_file(string prog_name, string file_name,int* data1,int* data2, int num_lines)
{ 
  /* put the values of two-column file into an array */
  ifstream file; 
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 2 columns
  if (num_columns(file) != 2)
    {
      cerr << prog_name << ": "  << file_name  << " should have 2 columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i];
    }
  file.close();
  return true; 
}
bool read_two_columns_file(string prog_name, string file_name,double* data1,double* data2, int num_lines)
{ 
  /* put the values of two-column file into an array */
  ifstream file; 
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 2 columns
  if (num_columns(file) != 2)
    {
      cerr << prog_name << ": "  << file_name  << " should have 2 columns\n";
      file.close();
      return false;
    }

  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i];
    }
  file.close();
  return true; 
}
bool read_two_columns_file(string prog_name, string file_name,int* data1,double* data2, int num_lines)
{ 
  /* put the values of two-column file into an array */
  ifstream file; 
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 2 columns
  if (num_columns(file) != 2)
    {
      cerr << prog_name << ": "  << file_name  << " should have 2 columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i];
    }
  file.close();
  return true; 
}


bool read_three_columns_file(string prog_name, string file_name,int* data1,int* data2, int* data3, int num_lines)
{ 
  /* put the values of three-column file into an array */
  ifstream file; 
  int num_col=3;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 3 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i];
    }
  file.close();
  return true; 
}
bool read_three_columns_file(string prog_name, string file_name,string* data1,int* data2, double* data3, int num_lines)
{ 
  /* put the values of three-column file into an array */
  ifstream file; 
  int num_col=3;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 3 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i];
    }
  file.close();
  return true; 
}
bool read_three_columns_file(string prog_name, string file_name,int* data1,int* data2, double* data3, int num_lines)
{ 
  /* put the values of three-column file into an array */
  ifstream file; 
  int num_col=3;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 3 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i];
    }
  file.close();
  return true; 
}
bool read_three_columns_file(string prog_name, string file_name,string* data1,double* data2, double* data3, int num_lines)
{ 
  /* put the values of three-column file into an array */
  ifstream file; 
  int num_col=3;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 3 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i];
    }
  file.close();
  return true; 
}
bool read_three_columns_file(string prog_name, string file_name,string* data1,int* data2, int* data3, int num_lines)
{ 
  /* put the values of three-column file into an array */
  ifstream file; 
  int num_col=3;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 3 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i];
    }
  file.close();
  return true; 
}
bool read_three_columns_file(string prog_name, string file_name,double* data1,double* data2, double* data3, int num_lines)
{ 
  /* put the values of three-column file into an array */
  ifstream file; 
  int num_col=3;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 3 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i];
    }
  file.close();
  return true; 
}
bool read_three_columns_file(string prog_name, string file_name, int* data1,double* data2, double* data3, int num_lines)
{ 
  /* put the values of three-column file into an array */
  ifstream file; 
  int num_col=3;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 3 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i];
    }
  file.close();
  return true; 
}
bool read_four_columns_file(string prog_name, string file_name,string* data1,int* data2, int* data3, double* data4, int num_lines)
{ 
  /* put the values of four-column file into an array */
  ifstream file; 
  int num_col=4;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 4 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i] >> data4[i];
    }
  file.close();
  return true; 
}
bool read_four_columns_file(string prog_name, string file_name,int* data1,double* data2, double* data3, double* data4, int num_lines)
{
  /* put the values of four-column file into an array */
  ifstream file; 
  int num_col=4;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 4 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i] >> data4[i];
    }
  file.close();
  return true; 
}
bool read_four_columns_file(string prog_name, string file_name,string* data1,string* data2, int* data3, double* data4, int num_lines)
{ 
  /* put the values of four-column file into an array */
  ifstream file; 
  int num_col=4;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 4 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i] >> data4[i];
    }
  file.close();
  return true; 
}
bool read_four_columns_file(string prog_name, string file_name,string* data1,double* data2, double* data3, double* data4, int num_lines)
{ 
  /* put the values of four-column file into an array */
  ifstream file; 
  int num_col=4;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 4 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i] >> data4[i];
    }
  file.close();
  return true; 
}

bool read_four_columns_file(string prog_name, string file_name,string* data1,string* data2, double* data3, double* data4, int num_lines)
{ 
  /* put the values of four-column file into an array */
  ifstream file; 
  int num_col=4;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 4 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i] >> data4[i];
    }
  file.close();
  return true; 
}
bool read_four_columns_file(string prog_name, string file_name, int* data1, string* data2, int* data3, int* data4, int num_lines)
{
/* put the values of four-column file into an array */
  ifstream file; 
  int num_col=4;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 4 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i] >> data4[i];
    }
  file.close();
  return true; 
}
bool read_four_columns_file(string prog_name, string file_name, char* data1, double* data2, int* data3, int* data4, int num_lines)
{
  /* put the values of four-column file into an array */
  ifstream file; 
  int num_col=4;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 4 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i] >> data4[i];
    }
  file.close();
  return true; 
}

bool read_five_columns_file(string prog_name, string file_name,int* data1,int* data2, int* data3, int* data4, int* data5, int num_lines)
{ 
  /* put the values of five-column file into an array */
  ifstream file; 
  int num_col=5;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 5 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i] >> data4[i] >> data5[i];
    }
  file.close();
  return true; 
}

bool read_five_columns_file(string prog_name, string file_name, int* data1, char* data2, double* data3, int* data4, int* data5, int num_lines)
{
  /* put the values of five-column file into an array */
  ifstream file; 
  int num_col=5;
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // check that the file has 5 columns
  if (num_columns(file) != num_col)
    {
      cerr << prog_name << ": "  << file_name  << " should have " << num_col << " columns\n";
      file.close();
      return false;
    }
  for(int i = 0; i < num_lines; i++)
    {
      file >> data1[i] >> data2[i] >> data3[i] >> data4[i] >> data5[i];
    }
  file.close();
  return true; 
}



bool read_clu_file(string prog_name, string file_name,int* data, int num_lines, int& num_cells)
{ 
  /* read a clu file 
  
     data should have one column per line
     the first line goes into num_cells
     the data array should be the length of the file -1
     the rest in the data array
  */
  ifstream file; 
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // get first line; number of cells
  file >> num_cells;
  // then get the rest of the file
  for(int i = 1; i < num_lines; i++)
    {      
      file >> data[i-1];
    }
  file.close();
  return true; 
}
bool read_fet_file(string prog_name, string file_name, int** data, // should be 2d array data[column][row]
		   // data size should be num_lines-1
		   int num_lines) // num_lines in entire file, including first one
{ 
  /* read a fet file

     the first line has tne number of column and the rest the features
  */
  int num_col;
  string line;
  ifstream file; 
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // get first line, should be number of column in file
  file >> num_col;
  getline(file,line);
  getline(file,line);
  if ( num_col != num_columns(line))
    {
      cerr << prog_name << ": number of columns in fet file is not what is "
	   << "on the first line of the file\n";
      cerr << num_col << " vs " << num_columns(line) << '\n';
      return false;
    }
  file.seekg(0,ios::beg);
  file >> num_col;  
  // then get the rest of the file
  for(int i = 1; i < num_lines; i++)
    {      
      for (int j = 0; j < num_col; j++)
	{
	  file >> data[j][i-1];
	}
    }
  file.close();
  return true; 
}
bool read_file_x_columns(string prog_name, string file_name,int num_col,double **data,int num_lines)
{
  /* read a file with x columns
   */
  string line;
  ifstream file; 
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  // get first line, check the number of columns
  getline(file,line);
  if ( num_col != num_columns(line))
    {
      cerr << prog_name << ": number of columns in file is not what is not what it should be\n";
      cerr << "should be " << num_col << " but is " << num_columns(line) << '\n';
      return false;
    }
  file.seekg(0,ios::beg);
  // then get the rest of the file
  for(int i = 0; i < num_lines; i++)
    {      
      for (int j = 0; j < num_col; j++)
	{
	  file >> data[j][i];
	}
    }
  file.close();
  return true; 
}
bool write_one_column_file(string prog_name, string file_name, int* data, int num_lines)
{
  /* write an array to a file */
  ofstream file; 
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  for (int i = 0; i < num_lines; i++)
    {
      file << data[i] << '\n';
    }
  return true;
}
bool write_clu_file(string prog_name, string file_name, int cell_num, int* data, int num_lines)
{
  /* save a clu file
     
     num_lines is the size of data array */
  ofstream file; 
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  file << cell_num << '\n';
  for (int i = 0; i < num_lines; i++)
    {
      file << data[i] << '\n';
    }
  return true;
}
bool write_fet_file(string prog_name, string file_name, 
		    int fet_columns, // first line
		    int** data, int num_lines) // for the data array
{
  /* write a fet file */
  ofstream file; 
  file.open(file_name.c_str());
  if (file.fail())
    {
      cerr << prog_name << ": unable to open " << file_name << '\n';
      return false;
    }
  file << fet_columns << '\n';
  int j;
  for (int i = 0; i < num_lines; i++)
    {
      for(j=0;j<fet_columns;j++)
	{
	  file << data[j][i] << ' ';
	}
      file << '\n';
    }
  return true;
}
