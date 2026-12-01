/*
 * C version of Diffusive Nested Sampling (DNest4) by Brendon J. Brewer
 *
 * Yan-Rong Li, liyanrong@mail.ihep.ac.cn
 * Jun 30, 2016
 *
 */

#ifndef _PyFuncs
#define _PyFuncs

#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION

#include <stdio.h>
#include <stdlib.h>
#include <Python.h>
#include <string.h>
#include <numpy/arrayobject.h>

PyObject* py_self_ = NULL;
int size_;

void set_py_self(PyObject* py_self) 
{ 
  Py_XINCREF(py_self);
  Py_XDECREF(py_self_);
  py_self_ = py_self; 
  return;
}

void set_size_(int size)
{
  size_ = size;
  return;
}

PyObject* get_npy_coords (const void *params) 
{
  double *pm = (double *)params;
  
  npy_intp shape[] = {size_};
  PyObject* c = PyArray_SimpleNew(1, shape, NPY_DOUBLE);
  if (c == NULL) 
  {
    PyErr_Print();
    exit(0);
  }
  double* data = (double*)PyArray_DATA((PyArrayObject *)c);
  memcpy(data, pm, size_*sizeof(double));
  //int i;
  //for (i = 0; i < size_; ++i) data[i] = pm[i];
  return c;
}

void py_from_prior(void *params)
{
  double *pm = (double *)params;
  
  // Call the Python method and get the Python return value.
  PyObject* result = PyObject_CallMethod(py_self_, "from_prior", "");
  if (result == NULL) 
  {
    PyErr_Print();
    Py_XDECREF(result);
    exit(0);
    return;
  }
  
  // Parse that return value as a numpy array.
  PyObject* rarray = PyArray_FROM_OTF(result, NPY_DOUBLE, NPY_ARRAY_IN_ARRAY);
  if (rarray == NULL || PyErr_Occurred() != NULL ||
      (int)PyArray_NDIM((PyArrayObject *)rarray) != 1 ||
      (int)PyArray_DIM((PyArrayObject *)rarray, 0) != size_) 
  {
    PyErr_Print();
    Py_DECREF(result);
    Py_XDECREF(rarray);
    exit(0);
    return;
  }
  
  double* data = (double*)PyArray_DATA((PyArrayObject *)rarray);
  memcpy(pm, data, size_*sizeof(double));
  //int i;
  //for (i = 0; i < size_; ++i)
  //{ 
  //  pm[i] = data[i];
  //}

  Py_DECREF(result);
  Py_DECREF(rarray);
  return;
}

double py_perturb (void *params) 
{
  double *pm = (double *)params;
  
  PyObject* c = get_npy_coords(params);
  
  // Call the Python method and get the Python return value.
  // "O" means the argument is a pyobject
  PyObject* result = PyObject_CallMethod(py_self_, "perturb", "O", c);
  
  if (result == NULL || PyErr_Occurred() != NULL) 
  {
    PyErr_Print();
    Py_DECREF(c);
    Py_XDECREF(result);
    exit(0);
    return 0.0;
  }

  double log_H = PyFloat_AsDouble(result);
  Py_DECREF(result);
  if (PyErr_Occurred() != NULL) 
  {
    PyErr_Print();
    Py_DECREF(c);
    exit(0);
    return 0.0;
  }

  double* data = (double*)PyArray_DATA((PyArrayObject *)c);
  memcpy(pm, data, size_*sizeof(double));
  //int i;
  //for (i = 0; i < size_; ++i) pm[i] = data[i];
  
  Py_DECREF(c);
  return log_H;
}

 // Likelihood function
double py_log_likelihood(const void *params) 
{
  if (size_ == 0) return 0.0;
    
  PyObject* c = get_npy_coords(params);
  
  // Call the Python method and get the Python return value.
  // "O" means the argument is a pyobject
  PyObject* result = PyObject_CallMethod(py_self_, "log_likelihood", "O", c);
  Py_DECREF(c);
  if (result == NULL) 
  {
    PyErr_Print();
    Py_XDECREF(result);
    exit(0);
    return -INFINITY;
  }

  // Parse as double.
  double log_like = PyFloat_AsDouble(result);
  if (PyErr_Occurred() != NULL) 
  {
    PyErr_Print();
    Py_DECREF(result);
    exit(0);
    return -INFINITY;
  }
  
  Py_DECREF(result);
  return log_like;
}

// Likelihood function
double py_log_likelihood_initial(const void *params) 
{
  if (size_ == 0) return 0.0;
    
  PyObject* c = get_npy_coords(params);
  
  // Call the Python method and get the Python return value.
  // "O" means the argument is a pyobject
  PyObject* result = PyObject_CallMethod(py_self_, "log_likelihood_initial", "O", c);
  Py_DECREF(c);
  if (result == NULL) 
  {
    PyErr_Print();
    Py_XDECREF(result);
    exit(0);
    return -INFINITY;
  }

  // Parse as double.
  double log_like = PyFloat_AsDouble(result);
  if (PyErr_Occurred() != NULL) 
  {
    PyErr_Print();
    Py_DECREF(result);
    exit(0);
    return -INFINITY;
  }
  
  Py_DECREF(result);
  return log_like;
}

void py_print_particle(FILE *fp, const void *params)
{
  int i;
  double *pm = (double *)params;
  for(i=0; i<size_; i++)
  {
    fprintf(fp, "%e ", pm[i] );
  }
  fprintf(fp, "\n"); 
  return;
}

void py_restart_action(int iflag)
{
  return;
}

void py_accept_action()
{
  PyObject* result = PyObject_CallMethod(py_self_, "accept_action", NULL);
  if (result == NULL || PyErr_Occurred() != NULL) 
  {
    PyErr_Print();
    Py_XDECREF(result);
    exit(0);
    return;
  }

  Py_DECREF(result);
  return;
}

void py_kill_action(int i, int i_copy)
{
  PyObject* result = PyObject_CallMethod(py_self_, "kill_action", "ii", i, i_copy);
  if (result == NULL || PyErr_Occurred() != NULL) 
  {
    PyErr_Print();
    Py_XDECREF(result);
    exit(0);
    return;
  }

  Py_DECREF(result);
  return;
}
#endif
