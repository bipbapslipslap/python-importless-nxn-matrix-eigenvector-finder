#Manual 2x2 matrix eigenvector finder (NO IMPORTS)
#First step find eigenvalues then eigenvectors

print("Welcome to 2x2 eigenvector finder")
input_matrix = input("Please type in the matrix elements seperated by a comma (assume left to right, so 1,2,3,4 gives the 2x2 matrix with 1,2 on top then 3,4 on the bottom): ")
#currently we have a string of numbers "1,2,3,4", turn it [1,2,3,4] a list
c_list = [float(x) for x in input_matrix.split(",")]

#first to find eigenvalues we know that det([A - lambda*I]) = 0
#the final matrix formed should be [0th list element - lambda, 1st element, 2nd element, 3rd element - lamda]
#All assuming I is the identity matrix [1,0 | 0,1] and A is the input matrix
#This means a quadratic is formed

#-b +/- sqrt(b^2 - 4ac) /2
#set up quadratic equation parameters

b = -(c_list[0] + c_list[3])
c = (c_list[0] * c_list[3]) - (c_list[1] * c_list[2])
#a = 1
#find discriminant for easier calculations uisng ** 0.5 as a square root
pre_disc = (b**2 - (4*c))
if pre_disc >= 0:
    disc = (b**2 - (4*c)) ** 0.5
    #same as pre_disc ** 0.5
else:
    disc = (abs(pre_disc))**0.5 * 1j
    #1j is imaginary and creates complex eigenvalues

lambda1 = (-b + disc)/2
lambda2 = (-b - disc)/2

print("The eigenvalues of the given matrix are: ", lambda1, "and", lambda2)

#Theoretically all parametrized 2d eigenvectors can exist with a fixed x coordinate of 1 (or the vx parameter) | This also means that the second parameter must be -(element 0 - lambda)/element 1
#Use an if to check for div by zero errors, then if present use 2nd row of system of equations to solve for "un-parametrized" eigenvector
#This theory only works on non-perpendicular vectors, because some 2d eigenvectors that are exactly vertical cannot have an x coordinate of 1 unless their y is infinite (impossible), so the else uses the dot product
#The dot product the A - I*lambda row has with the eigenvector must be 0, or a 90 degree flip, the eigenvector must be the 2d normal of the row and since both the rows are scalar multiples and the eigenvector is parametrized, it doesn't matter which of the two rows are chosen
#This means the fully vertical eigenvector cannot have a fixed x coordinate of 1

if c_list[1] != 0:
    eigONE_vector = [1, -(c_list[0] - lambda1)/c_list[1]]
else:
    eigONE_vector = [-(c_list[1]), c_list[0] - lambda1]
if eigONE_vector == [0.0, 0.0]:
    eigONE_vector = [-(c_list[3] - lambda1), c_list[2]]

if c_list[1] != 0:
    eigTWO_vector = [1, -(c_list[0] - lambda2)/c_list[1]]
else:
    eigTWO_vector = [-(c_list[1]), c_list[0] - lambda2]
if eigTWO_vector == [0.0, 0.0]:
    eigTWO_vector = [-(c_list[3] - lambda2), c_list[2]]
    
print("The first eigenvector of the given matrix is: ", eigONE_vector)
print("The second eigenvector of the given matrix is: ", eigTWO_vector)
                 
                
