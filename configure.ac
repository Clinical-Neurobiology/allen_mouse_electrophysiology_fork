# Process this file with autoconf to produce a configure script.
AC_PREREQ(2.62)
AC_INIT([allen_mouse_electrophysiology],[0.03])
AC_COPYRIGHT([Copyright (C) 2013 Kevin Allen])
AM_INIT_AUTOMAKE
AC_CONFIG_SRCDIR([src/cpp_prog/firing_rate.cpp])
AC_CONFIG_HEADERS([config.h]) 
AC_DEFINE([PACKAGE_COPYRIGHT],["Copyright (C) 2013 Kevin Allen"],[Copyright for the package])
AC_PROG_CC
AC_PROG_CXX
AM_PROG_CC_STDC
AC_PROG_SED
AM_PROG_CC_C_O
AC_PROG_INSTALL
AC_PROG_RANLIB
AC_SEARCH_LIBS([fftw_execute],[fftw3]) # not working
AC_SEARCH_LIBS([sqrt],[m])
AC_CHECK_HEADERS(stdlib.h string.h sys/time.h unistd.h)
AC_FUNC_MALLOC
AC_PREREQ
AC_TYPE_OFF_T
AC_CONFIG_FILES([Makefile src/lib/Makefile src/cpp_prog/Makefile src/shell_scripts/Makefile data/Makefile]) ## generate Makefile from Makefile.in
AC_OUTPUT
