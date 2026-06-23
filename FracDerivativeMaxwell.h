/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */
                                                                        
// $Prepared on: March 16, 2026
// $Revised on: March 17, 2026
                                                                        
// Written by: Ajaykumar D. Patel, University at Buffalo, NY
// Created: March 16, 2026
// Updated: March 17, 2026
//
// Description: This file contains the class interface for a 
// Fractional Derivative Maxwell model of the form:
// F + λ D^r[P] = Co D^q[u]
//
// Reference:

// Patel, A. D., Whittaker, A. S., and Constantinou, M. C. (2026). "Modeling 3D fluid viscous dampers for analysis of seismic isolation systems." 
// Journal of Structural Engineering, (Under Review).

// Makris, N., and Constantinou, M. C. (1990). "Viscous dampers: Testing, modeling, and application in vibration and seismic isolation." 
// Technical Report NCEER-90-0028, University at Buffalo, The State University of New York, Buffalo, NY.

// Makris, N., and Constantinou, M. C. (1991). "Fractional-derivative Maxwell model for viscous dampers."
// Journal of Structural Engineering, 117(9), 2708-2724.

//
// Inputs:
// $lambda : Relaxation time of the materials or devices (for linear Maxwell model, C/K)
// $Co     : Damping coefficient at zero frequency
// $r      : Order of the fractional derivative of the force (default = 1.0, linear Maxwell model)
// $q      : Order of the fractional derivative of the displacement (default = 1.0, linear Maxwell model)
// $mem    : Memory length for the fractional derivative (default = 500.0)

#ifndef FracDerivativeMaxwell_h
#define FracDerivativeMaxwell_h

#include <UniaxialMaterial.h>
#include <Vector.h>

class FracDerivativeMaxwell : public UniaxialMaterial
{
  public: 
    FracDerivativeMaxwell(int tag, double lambda, double Co, double r, double q, int mem); 
    FracDerivativeMaxwell();
    ~FracDerivativeMaxwell();	


    const char *getClassType(void) const {return "FracDerivativeMaxwell";};

    int setTrialStrain(double strain, double strainRate = 0.0); 
    double getStrain(void); 
    double getStress(void);
    double getTangent(void);
	
    double getInitialTangent(void);
    double getDampTangent(void);


    int commitState(void);
    int revertToLastCommit(void);    
    int revertToStart(void);        

    UniaxialMaterial *getCopy(void);
    
    int sendSelf(int commitTag, Channel &theChannel);  
    int recvSelf(int commitTag, Channel &theChannel, 
                 FEM_ObjectBroker &theBroker);    
    
    void Print(OPS_Stream &s, int flag =0);
    
  protected:
    
  private:
        // Fixed Input Material Variables
    double lambda;
    double Co;
    double r; 
    double q;
	
    int mem;

    double strain;
    double stress;

    Vector dispHistory;
    Vector forceHistory;

    Vector fact_r;
    Vector fact_q;

    double h;
};

#endif
