// Bind the constitutive law of each material group to its primary mesh material region.
Group {
  ConductorMaterialRegions = Region[{}];
  PassiveMaterialRegions = Region[{}];
  For material In {1:NumMaterialRegions}
    // Parentheses force a scalar tag: without them GetDP expands the list.
    MaterialRegion~{material} = Region[{(MaterialRegionTags(material - 1))}];
    If(MaterialIsConductor(material - 1))
      ConductorMaterialRegions += Region[{MaterialRegion~{material}}];
    Else
      PassiveMaterialRegions += Region[{MaterialRegion~{material}}];
    EndIf
  EndFor
  DomainCWithI = Region[{Terminals}];
  DomainC = Region[{ConductorMaterialRegions, Earth, EarthPml}];
  DomainCC = Region[{Air, AirPml, PassiveMaterialRegions}];
  Domain_Mag = Region[{DomainC, DomainCC}];
}

Function {
  For material In {1:NumMaterialRegions}
    nu[MaterialRegion~{material}] = 1. / MaterialMu~{material};
    // The admittivity includes the losses of the constitutive law. Do not add a second
    // tan(delta) contribution.
    se[MaterialRegion~{material}] = Complex[MaterialYRe~{material}, MaterialYIm~{material}];
  EndFor
}
