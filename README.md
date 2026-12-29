![CI](https://github.com/PlutonianEmpire/stargen/actions/workflows/main.yml/badge.svg)

This is a fork of a version of stargen from https://github.com/omega13a/stargen

## New Features
- N/A

## TODO (Probably too optimistic given my limited abilities, but w/e.)
- Fixed IC 3094 Spectral types.
- Earthlike generation around B and A stars. (Unrealistic, I know.)
- Port over whatever additional changes made by sirus20x6.
- Fix certain rotational parameters.
- Add an export option to export planets to SpaceEngine .sc script.
- Fix distances of moons; they are currently based solely on hill spheres; making the innermost moons take 90 days to orbit a planet that is far from their sun(s).

## Build instructions
You need cmake, make, a C and C++ compiler, and the Boost development package:
- Cygwin: `gcc-core`, `gcc-g++`, `make`, `cmake` and `libboost-devel`
- Ubuntu and Debian: `g++`, `make`, `cmake` and `libboost-dev`

```bash
git clone https://github.com/PlutonianEmpire/stargen.git
cd stargen
cmake ./CMakeLists.txt
cmake --build .
```

## Tip use 
```bash
make -jx
```
where x is number of threads +1 to compile faster

## Command Line Usage
```
Usage: stargen [options] [system name]
  Options:
Seed values:
    -s#  Set random number seed [default: from time]
    -i#  Number to increment each random seed [default: 1]
    -n#  Specify number of systems [default: 1]
    -A#  set accretion dust density ratio_arg to # [default: 0.0]
    -q#  set accretion inner dust border to # [default: 0.3]
    -Q#  set accretion planetesimal seed eccentricity coefficient to # [default: 0.077]
Preset seeds:
    -k   Use known planets as planitesimal seeds [from internal tables]
    -K   Generate only known planets [from internal tables]
    -x   Use the Solar System's masses/orbits
    -a   Use the Solar System's masses/orbits varying Earth
Stars:
	Please note that for a custom star, you need to specify at least one of mass, luminosity,
	temperature or spectral type. Values you leave out are filled in from the main sequence
	table. Giants and other stars off the main sequence need a spectral type and a mass and/or
	a luminosity.
    -m#  Specify stellar mass # [fraction of Sun's mass] (optional if -y is used)
    -y#  Specify stellar luminosity # [fraction of Sun's luminosity] (optional if -m is used)
    -Y#  Specify minimum age for star (years) (optional) [default: 0]
    -MY# Specify maximum age for star (years) (optional) [default: 10 billion]. It can be up to
         13.8 billion, the age of the universe, and must not be lower than -Y
         A star is never older than its own lifetime, whatever -Y and -MY are
    -FeH# Specify metallicity # [Fe/H] (optional) [default: random]. 0 is the same as the Sun,
         0.3 is twice its metals and -0.3 is half. It can be from -3 to 1. For a predefined star,
         it replaces the published metallicity. The Sun itself always keeps its own
    -b#  The temperature of the star (optional if -B is used)
    -B   Spectral type of the star (optional if -b is used)
    -CB  Make this a circumbinary system like Tatoonine in Star Wars (optional)
    -w#  The mass of a companion star (optional and required if the -CB option is used)
    -j#  The luminosity of a companion star (optional and required if the -CB option is used)
    -X#  The temperature of a companion star (optional and required if the -CB option is used)
    -N   Spectral type of the companion star (optional and required if the -CB option is used)
    -d#  The distance to a companion star (optional and required if the -CB option is used)
    -f#  The eccentricity of the orbit of the companion star (optional and required if the -CB option is used)
         With -CB, planets only form beyond 9 times the distance in -d, as they do around one star. Nearer
         than that, there can only be a planet with gas that formed farther out and moved in
    -CBr The same as -CB, but rocky worlds can form anywhere that is stable, for science fiction. It also
         works with predefined stars that have planets around two stars, such as Delta Trianguli
  For a predefined star:
    -D   Use all of Dole's 16 nearby stars
    -D#  Use Dole's system #
    -F   Use all 34 AU systems
    -F#  Use AU system #
    -W   Use all 78 nearby stars taken from the Web
    -W#  Use Web system #
    -R   Use all 60001 fictious stars in the fictious Ring Universe galaxy
    -R#  Use Ring Universe system #
    -I   Use all 5001 fictious stars in IC 3094 that cham generated
    -I#  Use IC 3094 system #
    -U   Use all 1001 fictious stars in the Andromeda Galaxy that cham generated
    -U#  Use Andromeda Galaxy system #
    -M31     Use all 40001 fictious stars in the Andromeda Galaxy (M31), brighter stars that cham generated
    -M31A    Use all 150 fictious stars in nebula A of M31 that cham generated
    -M31B    Use all 143 fictious stars in nebula B of M31 that cham generated
    -M31C    Use all 636 fictious stars in nebula C of M31 that cham generated
    -M31D    Use all 501 fictious stars in nebula D of M31 that cham generated
    -M31E    Use all 1001 fictious stars in nebula E of M31 that cham generated
    -M31F    Use all 1201 fictious stars in nebula F of M31 that cham generated
    -M31G    Use all 501 fictious stars in nebula G of M31 that cham generated
    -M33     Use all 22001 fictious stars in the Triangulum Galaxy (M33) that cham generated
    -M81     Use all 50003 fictious stars in Bode's Galaxy (M81) that cham generated
    -M81C    Use all 5001 fictious stars in the core of M81 that cham generated
    -NGC300  Use all 10001 fictious stars in NGC 300 that cham generated
    -NGC404  Use all 5604 fictious stars in NGC 404 that cham generated
    -RU      Use all 32498 fictious stars in the core and first ring of the Ring Universe that cham generated
    Add a colon and Cham's number for a single star, such as -M31:15, -M81:L1, -RU:15 (first ring), -RU:C15 (core) or "-NGC404:proto A"
    -G   Use the 22 predefined stars from Star Trek
    -G#  Use Star Trek system #
    -PHL Use the 41 predefined stars listed at the Planetary Habitability Library
    -PHL#Use potentially habitable system #
    -l   List stars of selected table and exit
    -L   List stars of selected table as HTML and exit
Filters:
    Please note that these options are only usefull if you are making
	a large batch of systems and only want to save certain ones.
    -E   Only systems with earthlike planets
    -H   Only systems with habitable planets
    -2   Only systems with 2 or more habitable planets
    -3   Only systems with 3 or more habitable planets
    -T   Only systems with habitable superterrans (5 to 10 Earth masses, or 1.5 to 2.5 Earth radii)
    -P   Only systems with planets habitable by the Planetary Habitability Laboratory's criteria
    -J   Only systems with Jovian planets in habitable region
    -Ep -Hp -2p -3p -Tp -Pp  The same filters, but only planets count, not moons
    -Em -Hm -2m -3m -Tm -Pm  The same filters, but only moons count. These turn on -M
         With several p and m filters, a system has to pass all of them. Without a p or m,
         both planets and moons count (moons are only made with -M)
    -g   Include atmospheric gases
    -v   List verbosities [hex values] and exit
    -v#  Set output verbosity [hex value]
    -V   Use vector graphics [SVG] images [default: GIF]
    -z   Do numeric size check and exit
    -Z   Dump tables used for gases and exit
File specs:
    --   use stdout
    -o   Name for the output file(s) [default: taken from star name]
    -p   Path for where the output file(s) are saved [default: ./html]
    -u   Internet URL path for/in the output file(s) [default: none]
Output formats: (only one is generated) default HTML to file
    -c   Celestia .ssc to stdout
    -SE  SpaceEngine catalogs (.sc), best with -g and -M. The planets go to stdout. The stars, asteroids, comets
         and dwarf moons go to files of their own, in the current folder or the one after -p
    -SEns The same without the stars catalog, for planets around a star that SpaceEngine has
    -SEpak All of them in one .pak, which goes into SpaceEngine's addons folder. Also works with -SEns
    -C   Excel .csv [dl: no thumbnail html] to file
    -JS  JSON .json [dl: no thumbnail html] to file
    -e   Excel .csv to file
    -S   Vector graphics (SVG) to file
    -t   Text to stdout
    -sn# Number of decimal places for numbers
Other:
    -cores  Use as many processor cores as suit your computer, for many systems at once
    -cores# Use # processor cores [default: 1]. The systems are the same for any number
    -M   Generate moons (highly experimental and incomplete)
    -r   Allow planet migration after forming. (highly experimental)
    -belts  Add asteroid and Kuiper belts. The planets and moons are the same with and without them
    -belts# The same, with the # largest bodies of each belt in the Celestia or SpaceEngine file [default: 200]
    -comets  Add comets, with the most likely colors of their tails. The planets and moons are the same with and without them
    -comets# The same, with up to # comets for each star [default: 10], plus an interstellar one now and then
    -norings  Leave out the rings of planets
    -ak  Acknowledgement
    -ex  Examples
```

## Celestia files

The .ssc files (-c) need Celestia 1.7, because they give units, such as `Radius<km>` and `Period<y>`.
Each world has a BondAlbedo (sets its temperature), a GeomAlbedo (sets how bright it looks from far away)
and a SphAlbedo. Celestia builds from before June 2026 call the last one Reflectivity, so both names are there.
Dwarf planets have a radius from 300 to 2000 km and are too light to clear their orbits. Smaller worlds are
asteroids, and larger ones are planets. Moons with a radius below 200 km are dwarf moons.

## SpaceEngine files

The easiest way is a .pak, which has everything in it. Put it into SpaceEngine's addons folder as it is:

    stargen -s42 -m1 -g -M -SEpak

Or make separate files, which are easier to change:

    stargen -s42 -m1 -g -M -SE > "system.sc"

SpaceEngine crashes when a catalog file has more than 9999 lines. So system.sc only has the planets, dwarf
planets and large moons (and both stars of a pair). StarGen writes the rest to more files, such as
"Hadeus - stars.sc", "Hadeus - asteroids.sc", "Hadeus - comets.sc" and "Hadeus - b dwarf moons.sc" (one for
each planet). Files that are still too long are split again. They go into the current folder, or the one
after -p. "Hadeus - stars.sc" belongs in addons/catalogs/stars, and system.sc and all others in
addons/catalogs/planets. StarGen replaces its own files from an earlier run, but no others.

The stars catalog says where the system is. That place is made up, so change RA, Dec and Dist as you like.
Real stars from StarGen's tables don't get one, because SpaceEngine should have them already. To add planets
to any other star that SpaceEngine has, use -SEns and the star's name in SpaceEngine:

    stargen -s42 -m0.78 -g -M -SEns "Tau Ceti" > "system.sc"

Planets that SpaceEngine knows by the same name are replaced. -belts and -comets work too. Without -g,
SpaceEngine makes up the gases.

Some of what is in these files is estimated for SpaceEngine only, and isn't on StarGen's own pages: the heights
of the landscape (Surface), up to three cloud layers, the wind speeds (Climate) and the heat from tides. Worlds
get life only where they have a place for it (Marine, Terrestrial or Subglacial), and none if tides heat them
with more than 2 W/m2, about as much as Io. The sources are in spaceengine.cpp.

The stars of a pair are tilted at random, more so in wide and eccentric pairs, and their planets with them.
Stars that are close enough always show each other the same side (TidalLocked).

## Rings in Celestia

The .ssc files name ring textures that come with StarGen. Copy the files in celestia/textures/medres
(in the source, or beside the installed program) into the textures/medres folder of Celestia once.
Without them Celestia draws the rings as solid discs.

## Stars that Celestia doesn't have

Celestia 1.7 doesn't have nine of the stars in StarGen's tables: 41 Arae B, Antares B, Chi1 Orionis B,
GJ 1243, GJ 2005 A, B and C, HD 102365 B and HD 50281 B. Copy celestia/extras/stargen-stars.stc into the
extras folder of Celestia once. Without it their planets don't show up.

## Asteroid and Kuiper Belts

`-belts` adds belts where planets leave room for them: asteroid belts just inside a gas planet, belts
between a gas planet and a smaller planet farther out, and a Kuiper belt outside the outermost planet.
The web pages show each belt with its edges, mass and ten largest bodies. Celestia has no belts of its
own, so the .ssc files have the 200 largest bodies of each belt, or as many as you ask for: `-belts1000`
makes them denser, and `-belts0` leaves the bodies out.

## Comets

`-comets` adds up to 10 comets to each star, or as many as you ask for: `-comets25`. Which kinds a star has
depends on its planets:

- Short-period comets need a Kuiper belt and a planet inside it that is heavy enough to steer them.
- Halley-type and long-period comets need planets that filled an Oort cloud long ago, and no companion star nearby.
- An interstellar comet passes by one in four stars.

The web pages have the size and orbit of each comet, and the most likely color of its tail. Dust tails have
the color of the star's light, or yellow-orange from sodium close to the star. Gas tails are blue. The head is often
green, but the tail never is. Our own Solar System (-x) gets ten real comets, 2I/Borisov and 3I/ATLAS.

Interstellar comets never return, because their orbits are hyperbolic. So are the orbits of some long-period
comets, such as about a third of them in a system with a planet like Jupiter.
Those work in Celestia 1.7. To see a comet's tail there, set the time close to the date in the .ssc file.

## HTML Output

![image](https://user-images.githubusercontent.com/5103327/202611592-becc5423-bad3-40ae-a075-0a1667ec0e87.png)

![sol](https://user-images.githubusercontent.com/5103327/202611824-00d230a4-3ace-4111-98a6-07b54285c309.png)
