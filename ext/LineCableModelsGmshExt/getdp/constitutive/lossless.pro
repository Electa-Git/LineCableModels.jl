// Admittivity [S/m] of a dielectric without conduction or polarization loss, as Formula{:lossless} of
// InsulationAdmittance and of SemiconAdmittance.
MaterialYRe~{material} = 0;
MaterialYIm~{material} = FEMOmega*Eps0*MaterialEpsR(material-1);
