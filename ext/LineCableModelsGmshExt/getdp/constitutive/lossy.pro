// Admittivity [S/m] of a dielectric with conduction, polarization loss and displacement current, as Formula{:lossy}
// of InsulationAdmittance and of SemiconAdmittance.
MaterialYRe~{material} = MaterialSigma(material-1) + FEMOmega*Eps0*MaterialEpsR(material-1)*MaterialTanDelta(material-1);
MaterialYIm~{material} = FEMOmega*Eps0*MaterialEpsR(material-1);
