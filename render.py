from OpenGL.GL import *
from OpenGL.GLU import *
from OpenGL.GLUT import *
from parser import parse #impoort parse function form parser.py
import math
import numpy as np #used for rotation matricies susch of those for calculating bond angles in global space

#<=======================init rendering and camera values=======================>

vertex_count_lat = 8 #vertical lines
vertex_count_lng = 8 #horozontal lines
radius = 0.5 #row of sphere

#first previous mouse values
previous_x = 0
previous_y = 0

#initial polar coordiantes for camera
camera_theta = 0 
camera_phi =  math.pi / 2 #level spheres equator
camera_r = 15 #semi zoomed out

#initial cartesian coordiantes for camera (perfectly line up wuith init polar coordinates)
camera_x = 15
camera_y = 0
camera_z = 0

click = False

sensitivity = 0.003 #how sensitive the camera rotation is to mouse movement

#<=======================define rendering and camera functions=======================>

def update(Value): #update time and calculate mouse accelaration (value is for the manditory data argument from glut timer func)
    glutPostRedisplay() #redraw the display
    glEnable(GL_DEPTH_TEST) #allows closer surfaces to hide further/obstructed ones
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT)
    camera()

    glutPassiveMotionFunc(mouse_movement) #calls mouse_movement function with x and y values included
    glutMouseFunc(mouse_click) #detects button presses, same idea as above

    glutTimerFunc(16, update, 0) #schedule update in 16 millisceonds (about 60fps -  1/60 = 0.0166..)

def mouse_movement(x,y): #handles mouse input and calculates mouse displacement used to rotate camera
    global previous_x, previous_y, camera_phi, camera_theta, camera_r #the last recorded mouse position used to calculate mouse displacement and the phi and theta and r values for the camera
    global camera_x, camera_y, camera_z #camera vlaues in cartesian co ordinates
    if click == True:
        x_displacement = x-previous_x #changes in x and y every frame
        y_displacement = y-previous_y
        print(x_displacement, y_displacement)

        camera_theta -= x_displacement * sensitivity #ccumulating mouse changes to camera angles multiplied by a sensitivity dampener
        camera_phi -= y_displacement * sensitivity

        camera_x = camera_r * math.cos(camera_theta) * math.sin(camera_phi) #uses same principles as for drawring the sphere for finding position of camera
        camera_y = camera_r * math.sin(camera_theta) * math.sin(camera_phi)
        camera_z = camera_r * math.cos(camera_phi)

    #update previous recorded mouse locations now camera calculations are done
    previous_x = x
    previous_y = y

def mouse_click(button, state, x, y): #only allows passive camera movement following left clicks
    global click #updates click condition
    if button == 0 and state == 1: #left mouse click button is clicked
        if click == False: #and if click is currently stll false
            click = True
        else:
            click = False

    print(button, state)

def camera():
    glMatrixMode(GL_PROJECTION)
    glLoadIdentity()
    gluPerspective(45, 1, 0.1, 100)

    glMatrixMode(GL_MODELVIEW)
    glLoadIdentity()

    gluLookAt(
        camera_x, camera_y, camera_z,    #cameras real 3d position
        0, 0, 0,  #what position the camera looks at
        0, 0, 1     #witch direction is up (z -defualt)
    )

def draw_sphere(offset): #defining a opengl display function

    cx,cy,cz = offset

    glColor3f(1, 0, 0)

    #solid sphere(triangles)
    for i in range (vertex_count_lng): #iterating through vertical lines
        phi = (math.pi) * (i/vertex_count_lng) #angle of vertical steps for any given vertex count by dividing vertex percentage multiplyer by radians in semi circle
        next_phi = math.pi * (i + 1) / vertex_count_lng #step angle for next vertex down
        for j in range (vertex_count_lat): #iterating through horozontal lines
            theta = 2*(math.pi) * (j/vertex_count_lat) #angle of horozontal steps for any given vertex count by dividing vertex percentage multiplyer by radians in circle
            next_theta = 2 * math.pi * (j + 1) / vertex_count_lat #step angle for next vertex across

            #(v0)----(v1)
            # |       |
            # |       |
            #(v2)----(v3)

            #vertices of the quad
            #open gl can only render lines points and triangle sos the quad neds to be broken down into 2 triangles

            #covert polar verticies to cartesian co ordiantes
            v0 = (cx + radius * math.cos(theta) * math.sin(phi), #finding opposite side (width wize length) using cos(on xy plane) while additionally multiplying by sin(phi) (proportion between hypot and opposite side on z plane - scales radius with polar angle) +offsets
                cy + radius * math.sin(theta) * math.sin(phi), #finding adjacent side (depth wize length) using sin(on xy plane) while additionally multiplying by sin(phi) (proportion between hypot and opposite side on z plane - scales radius with polar angle) +offsets
                cz + radius * math.cos(phi)) #finding adjacent side (height length) using cos(on z plane) +offsets
            
            v1 = (cx + radius * math.cos(next_theta) * math.sin(phi), #repeated steps for further angle increments to form all four verticies in grid pattern - to later construct into 2 triangles
                cy + radius * math.sin(next_theta) * math.sin(phi),
                cz + radius * math.cos(phi))
            
            v2 = (cx + radius * math.cos(theta) * math.sin(next_phi),
                cy + radius * math.sin(theta) * math.sin(next_phi),
                cz + radius * math.cos(next_phi))
            
            v3 = (cx + radius * math.cos(next_theta) * math.sin(next_phi),
                cy + radius * math.sin(next_theta) * math.sin(next_phi),
                cz + radius * math.cos(next_phi))
            
            glBegin(GL_TRIANGLES) #every 3 vertices stated past this declaration form 1 triangle

            # triangle 1
            glVertex3f(*v0) #unpacking x, y and z for each vertex
            glVertex3f(*v2)
            glVertex3f(*v1)

            # triangle 2
            glVertex3f(*v1)
            glVertex3f(*v2)
            glVertex3f(*v3)

            glEnd()

    #sphere wireframe(line loop)

    glColor3f(0, 0, 0)

    #latitude lines
    for i in range(vertex_count_lng): #uses same math for fidnding phi and theta increments and converting polar to cartesian co ordinates but instead has each vertice added to a wireframe loop (repeated below for longtitude)
        phi = math.pi * (i / vertex_count_lng)
        glBegin(GL_LINE_STRIP)
        for j in range(vertex_count_lat+1): #inner loops contain +1 to let them overlap (complete full latitudinal ring as gl line strip requires overlap to the start position)
            theta = 2 * math.pi * (j / vertex_count_lat)
            x = cx + radius * math.cos(theta) * math.sin(phi)
            y = cy + radius * math.sin(theta) * math.sin(phi)
            z = cz + radius * math.cos(phi)
            glVertex3f(x, y, z)
        glEnd()

    #longitude lines
    for j in range(vertex_count_lat):
        theta = 2 * math.pi * (j / vertex_count_lat)
        glBegin(GL_LINE_STRIP)
        for i in range(vertex_count_lng+1): #still contains +1 to reach final semi circle position
            phi = math.pi * (i / vertex_count_lng)
            x = cx + radius * math.cos(theta) * math.sin(phi)
            y = cy + radius * math.sin(theta) * math.sin(phi)
            z = cz + radius * math.cos(phi)
            glVertex3f(x, y, z)
        glEnd()

#<=======================retrive arrangment data=======================>

arrangment = parse() #call parse function in parser.py and set returned dictionary to arrangment

#<=======================3D render=======================>

glutInit() #initializes GLUT
glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGB | GLUT_DEPTH) #condigures window behaviour eg colour format
glutInitWindowSize(800, 800) #sets initial window size
glutCreateWindow(b"Solid Sphere") #creates window

def display(): #all displaying has to be in a single function so glut display func can display them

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

        #<=======================calculating rotation matrix of current atom using a parent atom(previous bonded atom)=======================>
        #used by each of the curretn atoms bonds to rotate their coordinate syetem and thus convert their coordiantes to global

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

        draw_sphere(offset) #draw current atoms sphere using offsets

        bond_angles = arrangment[atom]["bond_angles"] #define list of possible bond angles for atoms bonded to the current atom

        bonds = [] #list of bonds with the parent bond being the first bond (as it must recieve the 0,0 angle as it is aligned witht eh z axis of the current atom)
        if parent is not None: #if there is a parent, loop through the bonds and append the parent bond to the start of the list
            bonds = [b for b in arrangment[atom]["bonds"] if b["atom"] == parent]
        bonds += [b for b in arrangment[atom]["bonds"] if b["atom"] != parent] #loop through the bonds and add the remaining bonds that arnt the parent bond

        bond = 0 #counter for bonds (used to assign a bond angle)
        for i in bonds: #iterate through bonds

            if i["atom"] in atom_stack: #checks if that bond has already been rendered
                bond += 1 #increment bond counter
                continue

            polar, azimuthal = bond_angles[bond] #current azimuthal and polar bond angles
            polar *= (math.pi/180) #converts the bonds polar angle to radians
            azimuthal *= (math.pi/180) #converts the bonds azimuthal angle to radians
            bond += 1 #increment bond counter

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

        if a+1 == len(atom_stack): #if all atoms have been rendered (by checking if there is another atom to be rendered)
            molecule_rendered = True

        a+=1 #render the next atom

    glutSwapBuffers()

print("molecule render complete!")

glutDisplayFunc(display) #calls function when window needs to be drawn
glutTimerFunc(16, update, 0) #starts update function for first time
glutMainLoop() #starts event loop

#To-do:
#calculate and apply dihedral angles and bond twist using molecular mechanics force field energy minimisation 1st
#add cylinders in between atoms to represent bonds 2nd
#add ray casting to select atoms and provide information about selected atom (most likely via mendeleev) 3rd
#provide information via pubchem or other sources about whole molecule 4th
#add ability to start new molecules to define mixtures using "." 5th
#add more validation e.g. for missing brackets ot in future ring closes 6th