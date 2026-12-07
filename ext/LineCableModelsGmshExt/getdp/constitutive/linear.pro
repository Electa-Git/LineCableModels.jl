// Admittivity [S/m] of a conductor whose resistivity is linear in the temperature, as Resistivity.Formula{:linear}.
MaterialYRe~{material} = MaterialSigma(material-1)/(1 + MaterialAlpha(material-1)*(Temperature - MaterialT0(material-1)));
MaterialYIm~{material} = FEMOmega*(Eps0*MaterialEpsR(material-1));
