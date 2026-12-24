# Fred Hutch R


EasyBuild has three main R packages, R, R-bundle-CRAN, R-bundle-Bioconductor. The
The base R package was singnifigantly reduced with version R-4.0.0. 

### fhR-4.6.1  Dec 2026

Updating R4.4.2 too R4.6.1 with EasyUpdate 

== Updated Packages: 119
== New Packages: 8
== Dropped Packages: 239
== Reordered Packages: 96
== Total Packages: 453
Total packages: 230
The final package count at install time is 220

RPostgres 1.5.0
  namespace ‘DBI’ 1.3.0 is being loaded, but >= 1.4.0 is required
downgrade to 1.4.10


fts has been removed from CRAN

== build error rjags 5-6
Pin rjags 4-18: its system requirement is JAGS 4.x.y, so your JAGS 4.3.2 works,
 and the next release on CRAN is already 5-5.

== R2jags
Downgrade R2jags 0.9.-0 too 0.8-9

== RProtobuff
C++17 vs C++11 flags
because RProtoBuf's configure appends -std=gnu++11, while recent Abseil needs C++17.
created patch

== CaSpER
DESCRIPTION says version '0.2.0' but. I've been installing this exact version for years
from the same commit. The package version does not match the DESCRIPTION file.
fixed, 

### fhR-4.4.2  March 2025
   Fred Hutch R has shrunk in size becuase R-bundle-Bioconductor package. 

Updated Packages: 262
New Packages: 16
Dropped Packages: 290
