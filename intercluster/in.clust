# 3d Lennard-Jones melt
units		real
atom_style	full
dimension 3

# Define initial configuration 
variable dens equal 0.000002347
variable latconst equal round((1.0/${dens})^0.3333333)
variable N equal 512
variable nrep equal round((${N})^0.333333)
lattice 	sc ${latconst}
region	box block 0 1 0 1  0 1  units lattice
create_box	1 box
create_atoms 1 box
replicate ${nrep} ${nrep} ${nrep} 
#read_restart restart.beg
mass		1 25900.0
set type 1 charge		0.0
variable tstep equal 1.
timestep ${tstep}

#write_dump all atom init.lammpstrj modify scale no
variable Tdamp equal 100*${tstep}

group A type 1
#variable Nrun equal 1000000
variable Nrun equal 1000
variable Nsnaps equal 1000
variable Nequil equal 200000
variable Nf equal 200
variable Nther equal 10*${Nf}
variable Ne equal 1
variable Nr equal ${Nf}/${Ne}
variable Ndump equal ${Nrun}/${Nsnaps}
variable Nr_rdf equal 0.5*${Nrun}/${Ne}

variable Text equal  150.0
variable Text2 equal 350.0

velocity all create  ${Text2} 123456

# Define force field
variable Rc equal 92.99
variable Nint equal 20000
pair_style  table linear ${Nint} 
pair_coeff 1 1 pot.dat SARLI ${Rc}
neighbor	5.0 bin
neigh_modify	every 10 delay 0 check yes

thermo_style custom step temp ke  pe etotal press
thermo		100
fix integrate all nvt temp ${Text2} ${Text} ${Tdamp}
#fix integrate all nve
#fix resc all temp/rescale 1000 ${Text2} ${Text} 0.5 1.0

#dump trj1 all custom ${Ndump} equil.lammpstrj  id type id x y z vx vy vz 
#dump_modify trj1 sort id

run ${Nequil}
#unfix resc
unfix integrate
fix integrate all nvt temp ${Text} ${Text} ${Tdamp}

#compute msd A msd com yes
#fix msd A ave/time 1 1 500 c_msd[4] file A.msd

#compute msdm B msd com yes
#fix msdm B ave/time 1 1 500 c_msdm[4] file B.msd

#compute rdf all rdf 500  1 1 
#fix crdf all ave/time 1 ${Nr_rdf} ${Nrun} c_rdf[*] file clus.rdf mode vector ave running

#fix avtem all ave/time 1 ${Nther} ${Nther}  c_thermo_temp c_thermo_press  c_thermo_pe file thermoout.dat ave running
#write_restart   restart.equil1

#undump trj1

#dump trj1 all custom ${Ndump} run.lammpstrj  id type id x y z vx vy vz 
#dump_modify trj1 sort id

run		${Nrun}
#write_restart   restart.fin
