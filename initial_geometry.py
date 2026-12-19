from parser import parse #impoort parse function form parser.py
import math
import numpy as np #used for rotation matricies susch of those for calculating bond angles in global space + dot/cross product
from mendeleev import element #for extracting infomation regarding elements e.g. shell count

#<=======================retrive arrangment data=======================>

arrangment = parse() #call parse function in parser.py and set returned dictionary to arrangment

#<=======================convert local polar bond angles to global cartesian + define orbital oriantations=======================>

print("calculating initial molecular geometry...")

atom_stack = [list(arrangment.keys())[0]] #stack of atom to iterate through (starting with the first atom (via lsiting keys in dictionary and taking the first one)) -used to retrieve information about the atom
placed = {} #dictionary for placed atoms, contains information about parent(who their z axis is aligned to)
placed[atom_stack[0]] = {
    "offset": (0,0,0), #global coordiante offsets (0,0,0 for the first atom)
    "axis": [(1,0,0),(0,1,0),(0,0,1)], #global axis rotation reletive to global (used for calculating bonded atoms own rotation system) -first atoms axis are prefectly aligned with global hence x = (1,0,0)
    "parent": None #the dicionary key of the parent atom (first atom does not have a parent)
}

molecule_rendered = False
a=0
while not molecule_rendered:

    atom = atom_stack[a] #always pick the first atom in the stack
    parent = placed[atom]["parent"]
    offset = placed[atom]["offset"]
    arrangment[atom]["offsets"] = offset #append offsets to arragment dictionary (only transfer an atoms offsets to arrangment dictionary when it becomes current atom, and use placed to store offsets in the mean time to avoid any potential clashes)

#calculating rotation matrix of current atom using a parent atom(previous bonded atom)
#used by each of the current atoms bonds to rotate their coordinate syetem and thus convert their coordiantes to global

    if parent is not None: #if atom has a parent to claculate rotation of coordiante system from

        current_x, current_y, current_z = offset #offsets of current atom
    
        previous_x, previous_y, previous_z = placed[parent]["offset"] #offsets of parent atom
        previous_x_axis, previous_y_axis, previous_z_axis = placed[parent]["axis"] #axis rotations of the parent atom (used to help define the current atoms coordinate system rotation)

        displacement = [previous_x-current_x, previous_y-current_y, previous_z-current_z] #displacemnt vector between atoms
        magnitude = math.sqrt((displacement[0]**2)+(displacement[1]**2)+(displacement[2]**2)) #finding magnitude of dispalcemnt vector (using 3d pythagoras)

        #direction vector(normalized) from current atom pointing to previous
        direction = [displacement[0]/magnitude, displacement[1]/magnitude, displacement[2]/magnitude] #divide every displacment coordiante by the vectors magnitude (extracting direction)

        #calculating rotation matrix (expressed by 3 rows and 3 collumns, each collum dictates how mutch original x, y or z now points in x, y and z planes -therefore showing its rotation via that of each axis)

        #note - when computing the rotations of axis its good to think of the sphere as a cube with its faces being comaprable to the axis
        #finding the rotations of each axis of the current will allow the conversion between the bonds local cartesian and global cartesian coordiantes as we can apply the rotation of the axis the the local coordinates (as the essentailly represent the rotation of the coordinate system)
        z_axis = np.array(direction) #rotation of z axis (represented by how mutch the orgiginal z axis now inhabits x,y,z)- wich axis is aligned with the direction poinitng back to the previous atom is arbitary but will alow you to find the rotation of the other axis (with the additonal info of the previous rotations) -set as numpy array for advanced manipulation

        #now to find current x and y rotations try to minimize deviation form previous x and y rotations (instead of arbitrarily rotating along x and y axis while keeping z aligned) while still kepping both axis perpendicular to current z axis
        previous_x_axis = np.array(previous_x_axis) #convert to numpy array for dot product and matrix manipulation ect

        x_axis = previous_x_axis - np.dot(previous_x_axis, z_axis) * z_axis #finding axis that is perpendicular to z axis and deviates as little from original x axis as possible (i dont currently understand why the fdot product works this way but this is where my research has lead me and i understand the dot products mechanics otherwise)
        magnitude = math.sqrt(x_axis[0]**2 +x_axis[1]**2 + x_axis[2]**2) #finding magnitude of axis vector (using 3d pythagoras) -normalization was not needed on z axis as it was already the normalized direction vector (pointing back towards the bonded to atom)
        x_axis /= magnitude #remove magnitude of vecotor only leaving direction (normalized)

        y_axis = np.cross(z_axis, x_axis) #again i understand the princibles of the cross procuct but i dont not understand entierly its purpose in angle computation only that again this is where my research has landed me, howver it does of ocurse make sense that y can be computed cleanly and exactly given the 2 other axis as they have to both output the same perpendicular axis plane

        #using x, y and z rotations construct the rotation matrix to act on the local cartesian coordinates (derived directly form polar bond angles -not taking into account previous atom rotation)
        rotation_matrix = np.column_stack((x_axis, y_axis, z_axis)) #collumn stack takes multiple vecotrs and treats them as individual collumns, joining then to form a matrix (in this case dictating the rotation of each axis of the bond atom)

    else: #if no parent atom therfore no previous rotations
        x_axis, y_axis, z_axis = placed[atom]["axis"] #uses identity matrix (the first cooridnate sytem where every axis is perfectly aligned globally, e.g. x = [1,0,0])
        rotation_matrix = np.column_stack((x_axis, y_axis, z_axis)) #collumn stack takes multiple vecotrs and treats them as individual collumns, joining then to form a matrix (in this case dictating the rotation of each axis of the bond atom -perfectly aligned in this case)

    domain_angles = arrangment[atom]["bond_angles"] #define list of possible bond angles for atoms bonded to the current atom (additionally the left over bond angles are given to lone pairs)

    bonds = [] #list of bonds with the parent bond being the first bond (as it must recieve the 0,0 angle as it is aligned witht eh z axis of the current atom)
    if parent is not None: #if there is a parent, loop through the bonds and append the parent bond to the start of the list
        bonds = [b for b in arrangment[atom]["bonds"] if b["atom"] == parent]
    bonds += [b for b in arrangment[atom]["bonds"] if b["atom"] != parent] #loop through the bonds and add the remaining bonds that arnt the parent bond

    lone_pairs = arrangment[atom]["lone_pairs"] #number of lone pairs

    domains = []

    #add bonds list (parent atom still first)
    domains += bonds

    #add lone pairs (reperesented with "lone" string to allow for different handling) -add a lone string list item for how many lone pairs
    domains += ["lone"] * lone_pairs

    lone_pair_orientations = [] #list for the lone pair orbitals oriantations of current atom
    hybridisation = arrangment[atom]["hybridisation"] #hybridisation of current atom
    domain = 0 #counter for domains (used to assign a bond angle)
    for i in domains: #iterate through domains

        if not i == "lone":
            if i["atom"] in atom_stack: #checks if that bond has already been rendered
                domain += 1 #increment domain counter
                continue

        polar, azimuthal = domain_angles[domain] #current azimuthal and polar bond angles
        polar *= (math.pi/180) #converts the bonds polar angle to radians
        azimuthal *= (math.pi/180) #converts the bonds azimuthal angle to radians
        domain += 1 #increment bond counter

        #bond positions

        if not i == "lone": #only bonds
            bond_length = i["bond_length"]/50  #scaled down by 50 (bond lengths are arbitary and thus so is their scalar asloing as the sclaer applied is uniform and bond lengths maintain correct ratio)

            #coverting bond angles into cartesian offsets (azimuth and polar are equivelant to theta and phi and bond length is equivelent to row/radius) -this is only reletive to the bonded atom and is not global (as it does not take into account the bonded atoms reletive position or angle)
            local_x = bond_length * math.cos(azimuthal) * math.sin(polar)
            local_y = bond_length * math.sin(azimuthal) * math.sin(polar)
            local_z = bond_length * math.cos(polar)

            placed[atom]["axis"] = (x_axis, y_axis, z_axis) #store current coordiante system rotation in place of the place holder

            #apply the rotation matrix to the local bond coordinates to convert from local cartesian(derived directly from bond angles -assuming atom is perfectly level and aligned with global coordinates) to global cartesian(taking into account previous roation and full molecualr geometry)
            local = np.array([local_x, local_y, local_z]) #convert original local coordiantes to numpy array to multiply against the rotation matrix

            current_x, current_y, current_z = offset #offsets of current atom
            global_coordinates = rotation_matrix @ local #apply matrix multiplication -multiplies each value of the local vector(orignal x,y,z oriantations) by the rotation matrix collumn that dictates the oriantation of that axis in x, y and z then sums over the rows(the rows represnt the other axis oraintation in the same axis thus combining them to find total orantation of that axis)
            parent_position = np.array([current_x, current_y, current_z]) #convert current position of parent/bonded to atom into a numpy array for matrix addition

            global_coordinates += parent_position #add on the atoms position
            x,y,z = global_coordinates[0],global_coordinates[1],global_coordinates[2] #define final x, y and z values with finished global coordinates

            placed[i["atom"]] = { #placed values for atom bonded to current atom
                "offset": (x, y, z), #position of the new atom
                "axis": None, #placeholder, filled in later when this atom becomes the current atom
                "parent": atom #the name of the atom that placed it (current atom)
            }
            atom_stack.append(i["atom"]) #append the new atom bonded to current atom

        elif "p" in hybridisation: #if a hybridised lone pair and its orbitals contain p orbitals (no point in simualting a lone pair that could never have its hybridisation revised and join a delocalised structure)

            #record local direcion of lone pair orbitals
            local_direction_x = math.cos(azimuthal) * math.sin(polar) #no radius as we are finding direction not position
            local_direction_y = math.sin(azimuthal) * math.sin(polar)
            local_direction_z = math.cos(polar)

            #convert from local to global directions
            local_direction = np.array([local_direction_x, local_direction_y, local_direction_z]) #convert original local directions intonumpy array to multiply against the rotation matrix
            direction = rotation_matrix @ local_direction #apply matrix multiplication -multiplies each value of the local direction vector(orignal x,y,z oriantations) by the rotation matrix collumn that dictates the oriantation of that axis in x, y and z then sums over the rows(the rows represnt the other axis oraintation in the same axis thus combining them to find total orantation of that axis) -same process as above just a normalised vector(due to no radius) not a unit vector (direction not position)
            lone_pair_orientations.append(direction) #append orbital direction/orientation

    #when orbital oriantations have been collected for the current atom we can obtain the intial hybridisation from the arrangment dictionary and use it to define both how many unhbridised p orbitals are possible, and how many existing axis hybridisation has created and thus which axis the p orbitals need to be perpendicular to (as all 3 p orbitals are perpendicular to one another as they are individually alligned on their own axis e.g. x,y,z each)

    p = 0
    unhybridised_p_orientations = [] #left empty if no unhybridised p orbitals
    if element(arrangment[atom]["symbol"]).period > 1: #checks if atom has more than 1 shell meaning it can form p orbitals
        if hybridisation == None: #no / null hybridisation meaning all orbitals are unhybridised (and due to not being the first shell all 3 p orbitals are available and unhybridised)
            p = 3 #number of unhbridised p orbitals (max due to no hybridisation)
        else: #if there is hybridisation
            p = 3 - int(hybridisation[2]) #max p orbitals - the number following the "p" in hybridisation string, indicating number of p orbitals that are unhybridised (we know there will be a p number as the outer if statement asures this is not the first shell)
    else: #un able to contain p orbitals
        p = 0

    if p == 3: #all 3 p orbitals are all unhbridised so just oriantate all 3 to their axis respectivly (x,y,z), the rotation matrix provides the global directions of the local x,y and z axis thus oriantating all p orbitals
        unhybridised_p_orientations = [rotation_matrix[:, 0], rotation_matrix[:, 1], rotation_matrix[:, 2]] #: means select all from that dimesnsion e.g. select all rows from collumn index 1 ect (collumns of rotation matrix indicate where original/local x points in global coordinates)
    elif p == 2: #2 p orbitals are unhybridised, and as the hybridised bond plane is locally on the z axis (due to parent bond aligned with z axis), the two p orbitals must be oriantated on local x and y
        unhybridised_p_orientations = [rotation_matrix[:, 0], rotation_matrix[:, 1]]
    elif p == 1: #only 1 p orbital unhybridised so must be aligned on the local y axis, perpendicualr to xz hybridised plane (its the xz plane as the parent bond is always aligned to the z axis and that is a bond)
        unhybridised_p_orientations = [rotation_matrix[:, 1]]

    #we now have the orientations of all unhybridised p orbitals per atom and the orientations of all currently hybridised lone pair orbitals that contain p characters

    
    arrangment[atom]["unhybridised_p_orbitals"] = [{ #append dictionary for each unhybridised p orbital, containing its oriantaion and overlaps
        "orbital": f"{atom}_{n}", #unique identifier derrived from the identifier of the atom and a number within the orbital (number is arbitary and is only used to differentiate orbitals within an atom)
        "orientation": orientation, #oriantation (direction vector) of p orbital (only for 1 lobe but that is compansated for during oriantation check below)
        "overlaps": []
    } for n, orientation in enumerate(unhybridised_p_orientations)] #enumerate through unhybridised p orbitals (returns index and value), n (index) is used to define orbital id, and oriantation of orbital is defined by the enumerated value

    #append lone pair orientations
    arrangment[atom]["lone_pair_orientations"] = lone_pair_orientations

    if a+1 == len(atom_stack): #if all atoms have been rendered (by checking if there is another atom to be rendered)
        molecule_rendered = True

    a+=1 #render the next atom

#<=======================check if unhybridised p orbitals can overlap=======================>

#find bonded pairs by iterating through atoms and their bonds
for i in arrangment:
    for j in arrangment[i]["bonds"]:
        #calculate bond direction (calculate the direction vector for the sigma bond between the two atoms) -needs to be done for each bond pair and can not be stored prior as although all unhybridised p orbital oriantaions need to be taken into account for each atom only 1 bond direction for each pair, and a list would include many different bonds making it useless later on
        
        displacement = (np.array(arrangment[j["atom"]]["offsets"]) - np.array(arrangment[i]["offsets"])) #displacement vector between the bonded atom pair (np.array as it is easier than extracting individual values and doing individual subtraction, thus numpy strealmline vectro subtraction, unlike above where values where already correctly formatted for pairwise subtraction manually)
        magnitude = math.sqrt((displacement[0]**2)+(displacement[1]**2)+(displacement[2]**2)) #finding magnitude of dispalcemnt vector (using 3d pythagoras)

        #direction vector(normalized) from current atom pointing to previous
        direction = [displacement[0]/magnitude, displacement[1]/magnitude, displacement[2]/magnitude] #divide every displacment coordiante by the vectors magnitude (extracting direction)


        #note that although perpendicular lines would always output 0 using dot product, vectors that are slightly not perpendicular would yeild different outouts for the same deviation due to different displacement magnitudes, thus the same deviation may or may not fall out of the threshold, this is why the vector is normalized
        #this is also applies to the oriantations as they are already normalized so they work with the normalised displacent vector and eachother, parralel checks work with equal magnitudes of 1 as if they are both perfectly aligned on the same axis (parralel) their output would be 1x1 =1
        for k in arrangment[i]["unhybridised_p_orbitals"]: #loop through atom 1s unhybridised p orbitals
            orientation_k = k["orientation"] #extract orientation
            if np.dot(direction, orientation_k) < 0.1 and np.dot(direction, orientation_k) > -0.9: #checking if each orbital is perpendicular to the bond direction (within a range)

                #loop through all of atom 2s unhybridised orbitals
                for l in arrangment[j["atom"]]["unhybridised_p_orbitals"]:
                    orientation_l = l["orientation"] #extract orientation
                    if np.dot(direction, orientation_l) < 0.1 and np.dot(direction, orientation_l) > -0.9: #checking if each orbital is perpendicular to the bond direction (within a range)

                        if abs(np.dot(orientation_l, orientation_k)) < 1.1 and abs(np.dot(orientation_l, orientation_k)) > 0.9: #checking if each pair of atom 1s unhybridsied p orbitals and atom 2s unhybridised p orbitals are parralel to eachother (within a range) -the dot products need to be absolute as there are two lobes of each p orbital and the oriantaion vectors only calculate 1 lobes direction, so if two opposite lobes are invloved in a dot product they will get a negetive 1(as they are directly opposite on same axis) despite being parralel overall

                            #we only need to define the overlaps from atom 1s persepective as atom 2 will eventually become atom 1 due to how the loop structure works
                            k["overlaps"].append(l["orbital"]) #append the overlap of atom 1 to the id of atom 2

print(arrangment)