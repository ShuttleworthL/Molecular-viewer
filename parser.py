from mendeleev import element #for extracting infomation regarding elements e.g. valence
import sys #for ending program
import urllib.request #for url retrieval from pubchem api
import urllib.parse
import json

#<=======================input=======================>

def parse(): #define function to retrive and parse smiles data (to be called in render.py)
    smiles_input = input("Please input a molecule's name (all caps) or its code in SMILES format: -Note metals are not currently supported in this version and molecular names have to be entered in all capitals").replace(" ", "") # takes in input and removes all white space throughout

    if smiles_input.isalpha() and smiles_input.isupper() and len(smiles_input) > 1: #checks if whole string is all caps and all aplphabetical and greater than 1 charachter (meaning molecular name isntead of smiles code)
        smiles_input =  urllib.parse.quote(smiles_input) #makes the smile input safe for url
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{smiles_input}/property/ConnectivitySMILES/JSON" #url to retrieve smiles code for molecule name 
        try:
            response = urllib.request.urlopen(url, timeout=10) #send api request to url(pubchem) -(wait maximum of 10s before raising timeout error)
            data = json.loads(response.read().decode("utf-8")) #read and decode api data
            print(data)
        except: #if error fetching smiles data
            print("Molecule name not recognised or found in database, please check your spelling or variation of the molecular name and try again, or enter manually using SMILES formatting")
            sys.exit()

        smiles_input = data["PropertyTable"]["Properties"][0]["ConnectivitySMILES"] #path to the smiles code from api result

    #<=======================validation=======================>

    print("retrieving moecular data...")

    non_metal_series = [ #series that make up the non metals (used to exclude metals)
        "Noble gases",
        "Halogens",
        "Nonmetals", #(not currently including metaloids due to diffrent rules)
    ]

    elements_included = [] #list of element symbols in order of mention in smiles input
    valences = [] #list of element valences (in alignment order to "elements_included")
    for i in range(len(smiles_input)):
        if smiles_input[i].isalpha() and smiles_input[i].isupper(): #if current string position is alphabetical and uppercase (signaling start of a periodic symbol)
            if i + 1 < len(smiles_input) and  smiles_input[i+1].isalpha() and smiles_input[i+1].islower(): #if next character is again alphabetical but lowercase (meaning a 2 char periodic symbol) (i + 1 < len(smiles_input) prevents checkign for 2 char if it is the last value in input)
                symbol = smiles_input[i] + smiles_input[i+1] #combine strings to form full periodic symbol
                elements_included.append(symbol)
            else: #if only a 1 char symbol
                symbol = smiles_input[i]
                elements_included.append(symbol) #only append the 1 char as it is the full symbol

    print(elements_included)
    valence_data = {} #store valence data during validation to minimize later queries on validated elements
    for i in elements_included: #warn about metals before exit
        current_element = element(i) #used to minimize mendeleev queries - thus
        try: #catch error at very first instance of caling data about element (indicating no such element exists)
            if current_element.series not in non_metal_series: #check element is non metal
                print("Metals where detected in your SMILES input -please only use non metals (currently not including metaloids)")
                sys.exit()
            elif current_element.series == "Noble gases": #check element is not a noble gas
                print("Noble gases where detected in your SMILES input -these do not form bonds")
                sys.exit()
            valence_data[i] = {
                "valence": current_element.nvalence()
            }
        except:
            print(f"Please check you correctly spelled or entered your elements correctly, or that they actually exist: {i} is not recognised")
            sys.exit()

    for i in elements_included: #number of valence electrons and number of electrons needed to respect octate rule (for each element)
        valence = valence_data[i]["valence"]
        remaining = 8 - valence
        valences.append(valence)

    #<=======================bonding arrangment=======================>

    print("decoding molecule...")

    def add_bond(a, b, bond_type, bond_length): #function to add a bond to both parties envolved in bond
        for x, y in ((a,b), (b,a)): #bond element a and element b from both atoms perspectives, e.g. carbon bonds with oxygen and oxygen bonds with carbon
            arrangment[x]["bonds"].append({ #append other atom y to atoms x's bonds
                "atom": y,
                "location": arrangment[y]["location"], #works as we only move forward so the atom we are bonding to has already been created
                "symbol": arrangment[y]["symbol"],
                "bond_type": bond_type,
                "bond_length": bond_length, #length of the bond
                "dihedral": False #possibility of this bonds twist forming a dihedral angle (false by default)
            })
    def get_bond_length(bond_type, a, b): #takes in bond type and two atoms
        #defining bond lengths (in pm)
        if bond_type == "-": #if single bond
            return (element(arrangment[a]["symbol"]).covalent_radius_pyykko + element(arrangment[b]["symbol"]).covalent_radius_pyykko)
        elif bond_type == "=": #if double bond
            return (element(arrangment[a]["symbol"]).covalent_radius_pyykko_double + element(arrangment[b]["symbol"]).covalent_radius_pyykko_double)
        elif bond_type == "#": #if triple bond
            return (element(arrangment[a]["symbol"]).covalent_radius_pyykko_triple + element(arrangment[b]["symbol"]).covalent_radius_pyykko_triple)

    arrangment = {} #bonds dictionary with each included element haaving a list of bonds and locations and strengths
    stack = [] #list of elements before the start of a branch to bond with at the end of the branch, in order of discovary to allow for nesting
    table = {} #dictionary for elements before the start of rings to bond with at the end of the ring, addressed by number
    pending = "-" #unless otherwise stated single bonds are infered
    last = None #no previous atom yet
    count = 0 #atom number 0

    i = 0
    while i < len(smiles_input): #loop through the smiles input forwards
        char = smiles_input[i] #current character
        if char.isalpha() and char.isupper(): #if an uppercase alphabetical symbol (indicating start of an atomic symbol)
            if i+1 < len(smiles_input) and smiles_input[i+1].isalpha() and smiles_input[i+1].islower(): #if smiles input is long enough to contain another char and that char is lowecase alphabetical (meaning 2 char atomic symbol)
                symbol = char + smiles_input[i+1] #full 2char atomic symbol string
            else:
                symbol = char #1 char atomic symbol

            count += 1 #atom discovered
            atom = f"{symbol}_{count}" #name of the atom made up of its count and atomic symbol
            arrangment[atom] = {
                "symbol": symbol,
                "location": list(range(i,i+len(symbol))), #all position the atom covers/exists in (in the string)
                "valence": valences[count-1], #valences lsit is synced with order of atoms in smiles input
                "bonds": [], #empty until add bond function is called
                "lone_pairs": None, #pairs of electrons not involved in bonding that occupy an electron domain
                "bond_angles": None,
                "hybridisation": None #no hyberdisation by default (hybirdisation is the mathmatical combination of electron orbitals to better suit geomatry (another explanation for atomic geomatry like VSEPR just using quantum mechanics))
            }
            if not last == None: #if there is a previous element to bind with
                bond_length = get_bond_length(pending, atom, last) #get bond length between the two atoms
                add_bond(atom, last, pending, bond_length) #add bond between the two atoms

            last = atom #set the last atom to the atom just proccesed
            pending = "-" #reset the bond type to single as single bonds can be infered so are default
            i += len(symbol) #move i forward by the length of the symbol
            continue #return to top to avoid incrementing i additonally

        elif char in "-=#": #current character is an explicit bond
            pending = char #set the current bond type to the char
        elif char == "(": #begining of a branch
            stack.append(last) #append the last verified atom to the stack (waiting for bonds outside of branch)
        elif char == ")": #end of a branch
            last = stack.pop() #remove the last atom from the stack as the branch it preceeded is now complete (additonally set the last element to the removded stack item, as it is able to form bonds outside the branch again)
        elif char.isnumeric() and char not in table: #if current character is a number (indicating ring start) and is not already recorded in the dictionary
            table[char] = {
                "start": last, #sets the rings start value to bond with the end later
                "start-end_bond": pending #bond before the ring number is the bond for the end ring atom
            }
            pending = "-" #reset pending to aovid start-end bond interprited as bond type with next ring atom
        elif char.isnumeric() and char in table: #already recorded ring start indicating ring closure
            start = table[char]["start"] #set start to that rings start value
            if table[char]["start-end_bond"] != "-":
                ring_bond = table[char]["start-end_bond"]
            else:
                ring_bond = pending #overwrite it with bond before ring closure (but if not mentioned it will be "-" by defualt so check if there was an explicit bond before the ring start)
            bond_length = get_bond_length(ring_bond, start, last) #get bond length between the two atoms
            add_bond(start, last, ring_bond, bond_length) #adds bond between start and end atoms of the ring
            table.pop(char) #removes dictionary item to allow that number to be reused later in the smiles input
            pending = "-" #reset pending to aovid start-end bond interprited as bond type with next atom

        i += 1 #increment i by 1 as all mentioned charachters where onyl 1 char long

    #<=======================add implicit hydrogens + calculate lone pairs=======================>

    for i in list(arrangment.keys()): #iterates through every key in dictionary via a copied list of the dictionary so that hwen appending to the original dictioanry the size of the iteration list doesnt change
        bond_types = [] #lsit of bond types per atom
        for j in arrangment[i]["bonds"]: #iterates through every bond in the atom
            bond_types.append(j["bond_type"]) #bond type for each bond


        value = 0
        for j in bond_types:
            bonds = "-=#"
            #total of all bond strengths (how many electrons it has gained from its covelant bonds)
            value += bonds.index(j) + 1 #retrieves current bond type from "bond_types" list then find the index of that bond in the string "bonds" and records its index (as the string is ordered by bond strength; index+1 = what level bond it is)

        if arrangment[i]["symbol"]  == "H": #explicit hydrogens are only edge case to octet rule as hydrogen and helium are the only non metals with 1 shell and helium is a noble gas so cannot be considered in bonding
            target = 2
        else:
            target = 8
        remaining_bonds = (target-arrangment[i]["valence"]-value) #how many electrons it still needs to gain from hydrogen bonds

        #//2 as lone "pairs" not lone electrons, as only lone pairs can occupy a electron domain
        lone_pairs = (arrangment[i]["valence"]-(target-arrangment[i]["valence"]))//2 #how many valence elctrons it has minus how many it needs to gain (as every electron you need to gain you need to give one away to share) - thus how many electrons are not involved in bonding
        arrangment[i]["lone_pairs"] = (lone_pairs) #set number of lone pairs

        j=0
        while j < remaining_bonds:
            symbol = "H"
            atom = f"{symbol}_{count}"
            arrangment[atom] = {
                "symbol": symbol,
                "location": "-", #no location in smiles input
                "valence": 1, 
                "bonds": [], #empty until add bond function is called
                "lone_pairs": 0, #hydrogen has 0 lone pairs always
                "bond_angles": None,
                "hybridisation": None
            }
            count += 1
            bond_length = get_bond_length("-", i, atom) #get bond length between the two atoms
            add_bond(i, atom, "-", bond_length) #implicit hydrogens alwyas have single bonds
            j+=1

    #<=======================classifying torsion/dihedral cabable bonds=======================>

    #identifying bonds which when twisted will form diheadral/torsion angles in the molecule (can only form with 4 or more atoms in sequence)
    for b in arrangment: #b indicating the theoretical second bond out of a 4 atom segment required to form a dihedral
        for c in arrangment[b]["bonds"]: #find the theoretical 3rd atom of the sequence

            #dictionary str key is specified with ["atom"] although it is not needed for b due to its iteration through arrangment

            for a in arrangment[b]["bonds"]: #find the theoretical 1st atom of the sequence
                if a["atom"] == c["atom"]: #exclude 1st bond being the 3rd bond
                    continue

                for d in arrangment[c["atom"]]["bonds"]: #find the 4th theoretical atom of the sequence
                    if d["atom"] == b or d["atom"] == a["atom"]: #exclude the 4th bond being the 2nd or 1st
                        continue

                    #now with a confirmed string of 4 atoms with B and C being the middle two atoms (thus capable of froming a dihedral) record the dihedral possibility for the C-B bond from both perspectives
                    c["dihedral"] = True #only need to physcially store the bond for c as the  outer loop will visit c again as b, still maintaining the bond from both perspectives

    #these are only the potential dihedral forming bonds as they are based on simple rules and the energy minimisation simulation will actually decide which bonds twist

    #<=======================bond angles (VSEPR)=======================>

    print("rendering...")

    for i in arrangment:
        if arrangment[i]["symbol"] == "H": #hydrogens only form 1 electron domain(their only single bond) so bond at 180 degress regardless (this includes both explicit hydeogens and implicit hydrogens that dont have lone pair attributes to allow for accurate bond angle calculations)
            bond_angles = [[0, 0]] #only a single bond
        else:
            electron_domains = len(arrangment[i]["bonds"]) + arrangment[i]["lone_pairs"] #sum of number of bonds and lone pairs

            #decide the furthest possible locations for all points around the sphere (changes for number of points(electron domains)) (position 0 is polar and position 1 is azimuthal) -hardcoded for now just for simplicity
            #doesnt take into account lone pairs other than their existance as a electron domain (e.g. no electron bullying)
            if electron_domains == 2:
                bond_angles = [[0, 0], [180, 0]]
            elif electron_domains == 3:
                bond_angles = [[0, 0], [120, 0], [120, 180]]
            elif electron_domains == 4:
                bond_angles = [[0, 0], [109.5, 0], [109.5, 120], [109.5, 240]]
            elif electron_domains == 5:
                bond_angles = [[0, 0], [180, 0], [90, 0], [90, 120], [90, 240]]
            elif electron_domains == 6:
                bond_angles = [[0, 0], [180, 0], [90, 0], [90, 90], [90, 180], [90, 270]]

        arrangment[i]["bond_angles"] = bond_angles #append full list of all posssible bond angles (cant define which bonds get what angles yet until a parent atom is defined in renderer - as the parent atom is aligned with the z axis of the atom thus must occupy the (0,0) bond)

    #<=======================initial hybridisation=======================>
    #hybridisation date is needed for obtaining epsilon and sigma values for each atom as hybridisation is effected by electron config 
    #(sigma and eplilon are the the lennard-jones equation parameters (equalibrium /0 potential distance and well depth)) (lennard jones equation describes short range repulsion and long range attraction (van der waals forces (2/3 of the intermolecualar foces)))

    for i in arrangment: #loop through atoms to assign their hybridisations
        electron_domains = len(arrangment[i]["bonds"]) + arrangment[i]["lone_pairs"] #sum of number of bonds and lone pairs
        if electron_domains != 1: #if only 1 electron domain the atom remains unhybirdised (not a unviersal rule but prodominatly works for non metals) else use electorn domain count (steric number) to make initial estimate of hybirdisation
            subshells = ["s",1,"p",3,"d",5] #list of subshells (not including f as f is not possible for outer shell hybridisation as there are only 6 domains avilable hence max is sp3d2) and list of each subshells max number of orbitals (alternating values)
            hybridisation = "" #temorary hybirdisation variable
            for j in range(0, len(subshells)-1, 2): #iterate through the possible shubshells (with step size 2 so j is only ever the subshell string, meanwhile the max number of orbitals per subshell can be found with j+1)
                hybridisation = f"{hybridisation}{subshells[j]}" #add subshell to the current hybridisation string

                if electron_domains - subshells[j+1] == 0: #if number steric number take max orbitals = 0, meaning enough orbitals in that subshell for the remaining electron domains, thus max number of orbitals for that subshell is needed
                    hybridisation = f"{hybridisation}{(subshells[j+1])}" #add max number of orbitals
                    break #all electron domains accounted for

                elif (electron_domains - (subshells[j+1])) > 0: #if number of domains is stil positive meaning there werent enough orbitals in that subshell for all domains, thus max number of orbitals for that subshell is needed
                    hybridisation = f"{hybridisation}{(subshells[j+1])}" #add max number of orbitals

                elif (electron_domains - (subshells[j+1])) < 0: #if number of domains is negetive meaning there were more than enough orbitals in that subshell for all domains, the max number of orbitals for that subshell is not needed
                    hybridisation = f"{hybridisation}{electron_domains - abs((electron_domains - (subshells[j+1])))}" #add the remaining number of orbitals to account for all electron domains (electron domains - absolute value of the overflow, thus the needed number of orbitals)
                    break #all electron domains accounted for
        arrangment[i]["hybridisation"] = hybridisation #assign current atoms temporary initial hybridisation (only initial hybridisation as it does not account for unhybridised lone pairs that want to join a delocalised/conjucated structure)

    print(arrangment)
    return arrangment