#!perl

use strict;
use Getopt::Long;
use MaterialsScript qw(:all);

use constant PI => 4 * atan2(1, 1);

##################################################################
#
# Description:
#
# Calculates the contact angle from the droplet centroid using
# the method of Hautman and Klein as described by Equation A1 
# from Fan and Cagin (JCP, 103, 9053, 1995).
# The input is a meso or atomistic trajectory and the output is a 
# study table. The surface normal should be in the Z direction.
#
# By Jason DeJoannis
# Last changed Dec 11 2014

# trajectory to analyze
my $docname = "SiO2 OH surface.xtd";

# set containing the beads/atoms of the droplet
my $dropletset = "DROPLET";

# set containing the beads/atoms at the top of the surface
my $surfaceset = "SURFACE";

# radius of free droplet or method name ("FromField")
my $R0 = "FromField";

##################################################################

my $doc;
eval{ $doc = Documents->ActiveDocument; };
if ($@)
{
	$doc = $Documents{$docname};
}
else
{
	my %Arg;
	GetOptions(\%Arg, "DropletSet=s", "SurfaceSet=s", "Radius=s");
	$dropletset = $Arg{DropletSet};
	$surfaceset = $Arg{SurfaceSet};
	$R0 = $Arg{Radius};
	print "User Inputs\n";
	while (my ($key, $value) = each(%Arg))
	{
		print $key." = ".$value."\n";
	}
}


my $trj = $doc->Trajectory;
my $isMeso = 0;
$isMeso = 1 if ($doc->UnitCell->Beads->Count > 0);

if ($R0 eq "FromField")
{
	$trj->CurrentFrame = 1;
	my $tmpDoc = Documents->New("Radius.xsd");
	$tmpDoc->CopyFrom($doc);
	$tmpDoc->UnitCell->Fields->Delete;
	$R0 = RadiusFromDensityField($tmpDoc, $dropletset, $isMeso);
}

my $Particles = "Atoms";
$Particles = "Beads" if ($isMeso);
my $DropletParticles = $doc->UnitCell->Sets($dropletset)->$Particles;
my $DropletCentroid = $doc->CreateCentroid($DropletParticles);
my $SurfaceParticles = $doc->UnitCell->Sets($surfaceset)->$Particles;
my $z_surf = $doc->CreateCentroid($SurfaceParticles)->CentroidXYZ->Z;

# sanity check the droplet density
my $mass = 0;
foreach (@$DropletParticles) { $mass += $_->Mass; }
my $volume = (4*PI/3) * ($R0 ** 3);
my $density = 1.660538921 * ($mass / $volume);
printf "Droplet mass= %g amu, density= %g g/cc\n", $mass, $density;
	

# direction=1 if droplet is above surface, -1 if below
my $direction = 1;
if ($z_surf > $DropletCentroid->CentroidXYZ->Z) { $direction = -1; }

my $std = CreateStudyTable();

for (my $i=1; $i<=$trj->NumFrames; $i++)
{
	$trj->CurrentFrame = $i;
	my $zcm = $direction*($DropletCentroid->CentroidXYZ->Z - $z_surf);
	$std->Cell($i-1,0) = $trj->FrameTime;
	$std->Cell($i-1,1) = $zcm;
	$std->Cell($i-1,2) = contactAngle($zcm,$R0);
}

$doc->Discard;



##########################################
# Subroutine to calculate the contact 
# angle given the z position of the 
# droplet centroid.
##########################################

sub contactAngle
{

	my ($zcm,$R0) = @_;
	my $LHS = $zcm / 2**(-4/3) / $R0;
	my $min = 1e6; my $theta_min;
	
	for (my $theta=0; $theta<180; $theta+=0.1)
	{
		my $RHS = RHS($theta);
		my $diff = $RHS - $LHS;
		if (abs($diff) < $min) 
		{
			$min = abs($diff); 
			$theta_min = $theta;
		}
	}

	if ($min < 0.1)
	{
		return $theta_min;
	}
	else
	{
		return -1;
	}
}




sub RHS
{
	my ($theta) = @_;
	my $cos = cos($theta*0.0174532925);
	my $f1 = ((1-$cos)/(2+$cos))**(1/3);
	my $f2 = (3+$cos)/(2+$cos);
	return $f1*$f2;
}

sub RadiusFromDensityField
{
	my $doc = shift;
	my $DropletSet = shift;
	my $isMeso = shift;
	
	my $module;
	if ($isMeso)
	{
		$module = Modules->Mesocite;
	}
	else
	{
		$module = Modules->Forcite;
	}
	$module->ChangeSettings([
		DensityFieldCreateIsosurfaces	=> "Yes",
		DensityFieldSetA		=> $DropletSet,
		DensityFieldUseCategory		=> "No",
		DensityFieldTrimOutput		=> "No",
	]);
	my $results = $module->Analysis->DensityField($doc);
	$doc->Discard;
	my $doc = $results->Structure;
	my $niso = $doc->UnitCell->Isosurfaces->Count;
	die "ERROR: The resulting system should only have one isosurface\n" if ($niso != 1);
	my $iso = $doc->UnitCell->Isosurface;
	# Changing isovalue to about 0.25 usually gives better estimate
	$iso->Isovalue = 0.25;
	my $V = $iso->EnclosedVolume;
	my $R = ( 0.75 * $V / PI ) ** (1/3);
	printf "RadiusFromDensityField: Enclosed volume %f, Equivalent radius %f\n", $V, $R;
	
	return $R;
}

sub CreateStudyTable
{
	my $std = Documents->New("ContactAngle.std");
	
	# Record the settings
	my $row=0;
	$std->ActiveSheet->Title = "Settings";
	$std->Cell($row,0) = "Input trajectory";
	$std->Cell($row++,1) = $docname;
	$std->Cell($row,0) = "Droplet set";
	$std->Cell($row++,1) = $dropletset;
	$std->Cell($row,0) = "Surface set";
	$std->Cell($row++,1) = $surfaceset;
	$std->Cell($row,0) = "Free droplet radius";
	$std->Cell($row++,1) = $R0;
	
	$std->InsertSheet(1,"Results");
	$std->ColumnHeading(0) = "Time (ps)";
	$std->ColumnHeading(1) = "Height";
	$std->ColumnHeading(2) = "Contact Angle";
	return $std;
}