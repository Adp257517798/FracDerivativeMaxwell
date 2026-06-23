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
                                                                                                                                          
// Written by: Ajaykumar D. Patel, University at Buffalo, NY
// Created: March 16, 2026
// Updated: June  23, 2026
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

#include <math.h>
#include <elementAPI.h>
#include <FracDerivativeMaxwell.h>
#include <Vector.h>
#include <Channel.h>
#include <OPS_Globals.h>
#include <Information.h>

static int numFracDerivativeMaxwell = 0;

// -----------------------------------------------------------------------
// OPS_FracDerivativeMaxwell: TCL parser
// Usage: uniaxialMaterial FracDerivativeMaxwell $tag $lambda $Co $r $q $mem
// -----------------------------------------------------------------------
void* OPS_FracDerivativeMaxwell(void)
{
    if (numFracDerivativeMaxwell == 0) {
        numFracDerivativeMaxwell++;
        opserr << "FractDerivativeMaxwell - Written by Ajaykumar D. Patel, University at Buffalo, 2026\n";
    }
	
	// Pointer to a uniaxial material that will be returned
    UniaxialMaterial *theMaterial = 0;
	
	int    iData[2];
    double dData[5];
	
    int numData = 1;
          // Check tag
    if (OPS_GetIntInput(&numData, iData) != 0) {
      opserr << "WARNING invalid Materialtag FracDerivativeMaxwell" << endln;
      return 0;
    }
    // Check if we have 2 or 4 or 5 input variables
    numData = OPS_GetNumRemainingInputArgs();    
    if (numData != 2 && numData != 4 && numData != 5) {
      opserr << "Invalid #args, want: uniaxialMaterial FracDerivativeMaxwell" << iData[0] <<  " lambda? Co? <r?> <q?> <memory?>" << endln;
      return 0;
    }
    
    if (OPS_GetDoubleInput(&numData, dData) != 0) {
      opserr << "Invalid #args, want: uniaxialMaterial FracDerivativeMaxwell" << iData[0] <<  " lambda? Co? <r?> <q?> <memory?>" << endln;
      
      return 0;   
    }


  if (numData == 2) {
    // Default variables
    dData[2] = 1.0;
    dData[3] = 1.0;
    iData[1] = 10;
  }
  
  if (numData == 4) {
    // Default variables
    iData[1] = 500;
  }
  if (numData == 5) {
      iData[1] = (int)dData[4];  // mem passed as 5th arg, cast double -> int
  }

    theMaterial = new FracDerivativeMaxwell(iData[0], dData[0], dData[1], dData[2], dData[3], iData[1]);
	
	  if (theMaterial == 0) {
    opserr << "WARNING could not create uniaxialMaterial of type FracDerivativeMaxwell Material\n";
    return 0;
  }
  return theMaterial;
}

// -----------------------------------------------------------------------
// Full constructor
// -----------------------------------------------------------------------
FracDerivativeMaxwell::FracDerivativeMaxwell(int tag, double lambdaVal, double C0Val, double rVal, double qVal, int memory)
    : UniaxialMaterial(tag, MAT_TAG_FracDerivativeMaxwell), lambda(lambdaVal), Co(C0Val), r(rVal), q(qVal), mem(memory),
    strain(0.0), stress(0.0), h(0.0), dispHistory(memory + 1), forceHistory(memory + 1), fact_r(memory + 1), fact_q(memory + 1)
{
    // --- Initialize zeroth coefficients ---
    fact_r(0) = 1.0;
    fact_q(0) = 1.0;

    for (int k = 1; k <= mem; k++) {
        double inv_k = 1.0 / static_cast<double>(k);
        fact_r(k) = fact_r(k - 1) * (1.0 - (r + 1.0) * inv_k);
        fact_q(k) = fact_q(k - 1) * (1.0 - (q + 1.0) * inv_k);
    }

    this->revertToStart();
}

// -----------------------------------------------------------------------
// Default constructor
// -----------------------------------------------------------------------
FracDerivativeMaxwell::FracDerivativeMaxwell()
    : UniaxialMaterial(0, MAT_TAG_FracDerivativeMaxwell), lambda(0.0), Co(0.0), r(0.0), q(0.0), mem(0),
    strain(0.0), stress(0.0), h(0.0), dispHistory(1), forceHistory(1), fact_r(1), fact_q(1)
{
    // empty
}

// -----------------------------------------------------------------------
// Destructor
// -----------------------------------------------------------------------
FracDerivativeMaxwell::~FracDerivativeMaxwell()
{
    // Vector members clean up automatically
}

// -----------------------------------------------------------------------
// setTrialStrain
// -----------------------------------------------------------------------
int FracDerivativeMaxwell::setTrialStrain(double eps, double rate)
{
    strain = eps;

    h = ops_Dt;
    if (h <= 0.0) h = 1e-8;

    double hr = pow(h, r);
    double hq = pow(h, q);

    double denom = hr * hq + lambda * hq;

    // sigma_P: fractional force history (m=1..mem, excludes current step)
    double sigma_P = 0.0;
    for (int m = 1; m <= mem; m++) {
        sigma_P += fact_r(m) * forceHistory(m - 1);
    }

    // sigma_u: l=0 is current strain, l=1..mem pulls from committed history
    double sigma_u = fact_q(0) * strain;
    for (int l = 1; l <= mem; l++) {
        sigma_u += fact_q(l) * dispHistory(l - 1);
    }

    stress = (Co * hr * sigma_u - lambda * hq * sigma_P) / denom;
	
    return 0;
}

// -----------------------------------------------------------------------
// Accessors
// -----------------------------------------------------------------------
double FracDerivativeMaxwell::getStrain(void)
{
    return strain;
}

double FracDerivativeMaxwell::getStress(void)
{
    return stress;
}

double FracDerivativeMaxwell::getTangent(void)
{
    return 0;
}

double FracDerivativeMaxwell::getInitialTangent(void)
{
    return 0;
}

double FracDerivativeMaxwell::getDampTangent(void)
{
    return 0.0;
}

// -----------------------------------------------------------------------
// State management
// -----------------------------------------------------------------------
int FracDerivativeMaxwell::commitState(void)
{
    // Shift history arrays (slot 0 = most recent committed value)
    // After shift: dispHistory(0) = u(i), dispHistory(1) = u(i-1), ...
    for (int i = mem; i > 0; i--) {
        dispHistory(i) = dispHistory(i - 1);
        forceHistory(i) = forceHistory(i - 1);
    }
    dispHistory(0) = strain;
    forceHistory(0) = stress;

    return 0;
}

int FracDerivativeMaxwell::revertToLastCommit(void)
{
    // Trial state is fully recomputed in setTrialStrain — nothing to revert
    return 0;
}

int FracDerivativeMaxwell::revertToStart(void)
{
    stress = 0.0;
    strain = 0.0;
    dispHistory.Zero();
    forceHistory.Zero();
    return 0;
}

// -----------------------------------------------------------------------
// getCopy
// -----------------------------------------------------------------------
UniaxialMaterial* FracDerivativeMaxwell::getCopy(void)
{
    FracDerivativeMaxwell* theCopy = new FracDerivativeMaxwell(
        this->getTag(), lambda, Co, r, q, mem);

    theCopy->strain = strain;
    theCopy->stress = stress;
    theCopy->dispHistory = dispHistory;
    theCopy->forceHistory = forceHistory;

    return theCopy;
}

// -----------------------------------------------------------------------
// sendSelf / recvSelf (stubs)
// -----------------------------------------------------------------------
int FracDerivativeMaxwell::sendSelf(int commitTag, Channel& theChannel)
{
    return 0;
}

int FracDerivativeMaxwell::recvSelf(int commitTag, Channel& theChannel,
    FEM_ObjectBroker& theBroker)
{
    return 0;
}

// -----------------------------------------------------------------------
// Print
// -----------------------------------------------------------------------
void FracDerivativeMaxwell::Print(OPS_Stream& s, int flag)
{
    s << "FracDerivativeMaxwell tag: " << this->getTag() << endln;
    s << "  lambda: " << lambda << "  Co: " << Co << endln;
    s << "  r: " << r << "  q: " << q << endln;
    s << "  memory: " << mem << endln;
    s << "  strain: " << strain << "  stress: " << stress << endln;
}