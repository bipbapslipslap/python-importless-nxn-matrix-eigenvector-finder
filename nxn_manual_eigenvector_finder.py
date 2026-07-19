#Manual eigenvector finder for ANY n*n matrix (NO IMPORTS)

print("Welcome to the n*n eigenvector finder")
input_string_matrix = input("What are the elements of your matrix, please list them left to right, top to bottom and seperated by commas(any non-square matrices will be rejected): ")

input_float_matrix = [float(x) for x in input_string_matrix.split(",")]

#best way to check for square matrix, automatically any even number of elements is not square
#so if len(input_float_matrix)/2 != integer
#if len(input_float_matrix) **0.5 != integer (natural number)
rows = len(input_float_matrix)**0.5
if (rows)%1 != 0:
    raise ValueError("The given matrix is not square")

print("Loading")

#Now gaussian elimination of the n*n matrix will have to be coded in
#for loops?
#After upper triangular form is reached calculate determinant | Don't know how we're going to get it from it's weird factored form to standard form for derivation in Newton's method
#Use newton's method to "find" lambda(s)
#first split rows using for loop
matrix = []
for n in range(0, len(input_float_matrix), int(rows)):
   matrix.append(input_float_matrix[n:n + int(rows)])
   
if abs(matrix[0][0]) < 1e-9:
    raise ValueError("The pivot is zero. Therefore the eigenvectors will be zero vectors: [0,0]")

print("Initial matrix: " + str(matrix))
#now that edge cases are handled, moving onto actual gaussian elimination, specifically the forward elimination part
#to "turn" a number into zero for example second row first element, we'd do row2 - (matrix[1][0]/matrix[0][0])row1 OR matrix[1] - (matrix[1][0]/matrix[0][0])*matrix[0]
N = int(rows)


for pivot in range(N):
    for target in range(pivot + 1, N):
        factor = matrix[target][pivot] / matrix[pivot][pivot]
        for col in range(N):
            matrix[target][col] = matrix[target][col] - (factor * matrix[pivot][col]) 

print("Upper triangular matrix: " + str(matrix))

#placeMatrix = matrix
def f(lam):
    UpperLam = []
    lamConstant = [x for x in input_float_matrix]
    if abs(lamConstant[0] - lam) < 1e-9:
        raise ValueError("Pivot cannot be zero")
    
    lamConstant[::N+1] = [i - lam for i in lamConstant[::N+1]]
    print("input_float_matrix after lambda: " + str(lamConstant))
    
    for n in range(0, len(lamConstant), int(rows)):
        UpperLam.append(lamConstant[n:n + int(rows)])
        print("pre UpperLam: " + str(UpperLam))
        
    for piv in range(N):
        for Target in range(piv + 1, N):
             Factor = UpperLam[Target][piv] / UpperLam[piv][piv]
             for Col in range(N):
                UpperLam[Target][Col] = UpperLam[Target][Col] - (Factor * UpperLam[piv][Col])
                print("post UpperLam: " + str(UpperLam))

    diagonals = sum(UpperLam, [])[::N+1]
    diagProd = 1
    for b in diagonals:
        diagProd = b * diagProd
    determinant = diagProd
    return determinant
print("The determinant of the input matrix before subtracted by lambda: " + str(f(0)))

#for newton's method we cannot calculate the actual derivivative because the determiant is in a very weird factored form, so we will approximate to 6 decimals the derivative of f(lam), this uses the fact that the slope of a tangent line at a point x for a function f(x) is lim h-->0 (f(x+h) - f(x))/h.
#Since we cannot factor things and cancel out the h we need to let h be a value close to zero but not too close to avoid float precision errors and catastrophic cancellation
def fprime(lam):
    h = 1e-6
    dxf = (f(lam + h) - f(lam))/h
    return dxf
def gprime(lam):
    h = 1e-6
    dxg = (g(lam+h) - g(lam))/h
    return dxg
#Onto the Newton function: lam_new = lam_old - f(lam_old)/f'(lam_old)

found_roots = []
def g(lam):
    denom = 1.0
    for r in found_roots:
        denom = denom * (lam - r)
    return f(lam)/denom

def Newton(attempt):
    lam = attempt
    attempts = 0
    while abs(g(lam)) > 1e-9:
        attempts += 1
        if attempts > 1000:
            raise ValueError("Newton's method could not solve")
            break
        lam = lam - g(lam)/gprime(lam)
    return lam

trys = 0
while len(found_roots) < N:
    trys += 1
    if trys > 20:
        raise ValueError(f"Could not find {N} real roots")
        break
    root = Newton(1.5 + trys)
    isDuplicate = False
    for r in found_roots:
        if abs(root - r) < 1e-6:
            isDuplicate = True
    if not isDuplicate:
        found_roots.append(root)

for P in range(len(found_roots)):
    if abs(found_roots[P]) < 1e-9:
        found_roots[P] = 0

print("Here are the eigenvalues of the given matrix: " + str(found_roots))

#eigenvalues have been found, time to use them to find the eigenvectors
#will use gaussian elimination in an augmentented with back substiutuion to find eigenvectors
#N amount of eigenvalues present
#first we have to subtract lambda on diagonals with a for loop
#N = len(found_roots)
final_eigenvectors = []
def vector(root):
    Ma = []
    M = [x for x in input_float_matrix]
    for i in range(0, len(M), N + 1):
        M[i] = M[i] - root
    for q in range(0, len(M), int(rows)):
        Ma.append(M[q:q + int(rows)])
    for piv in range(N):
        for Target in range(piv + 1, N):
             Factor = Ma[Target][piv] / Ma[piv][piv]
             for Col in range(N):
                Ma[Target][Col] = Ma[Target][Col] - (Factor * Ma[piv][Col])    
    
    v = [0.0] * N
    v[N-1] = 1.0
    for l in range(N - 2, -1, -1):
        dotsum = 0.0
        for L in range(l + 1, N):
            dotsum = dotsum + Ma[l][L] * v[L]
            
        v[l] = (-dotsum)/Ma[l][l]
    final_eigenvectors.append(v)

for root in found_roots:
    vector(root)

print("The final eigenvectors are: " + str(final_eigenvectors))
    
    
#done for the most part, can consider this project finished now

        
    

        








    



        
        
    
    
    




