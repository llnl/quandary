#include "util.hpp"

#include <algorithm>

// Suppress compiler warnings about unused parameters in code with #ifdef
#define UNUSED(expr) (void)(expr)


void printHelp() {
  printf("\nQuandary - Optimal control for open quantum systems\n");
  printf("\nUSAGE:\n");
  printf("  quandary <config_file> [--quiet] [--petsc-options \"options\"]\n");
  printf("  quandary --version\n");
  printf("  quandary --help\n");
  printf("\nOPTIONS:\n");
  printf("  <config_file>    TOML configuration file specifying system parameters\n");
  printf("  --quiet           Reduce output verbosity\n");
  printf("  --petsc-options   Pass options directly to PETSc/SLEPc (in quotes)\n");
  printf("  --version         Show version information\n");
  printf("  --help            Show this help message\n");
  printf("\nEXAMPLES:\n");
  printf("  quandary config.toml\n");
  printf("  mpirun -np 4 quandary config.toml --quiet\n");
  printf("  quandary config.toml --petsc-options \"-log_view -tao_view\"\n");
  printf("  mpirun -np 4 quandary config.toml --quiet --petsc-options \"-log_view -tao_view\"\n");
  printf("\n");
}

ParsedArgs parseArguments(int argc, char** argv) {
  ParsedArgs args;

  // Handle --help / --version anywhere on the command line, before any other
  // validation, so they work regardless of position or config-file validity.
  for (int i=1; i<argc; i++) {
    std::string arg = argv[i];
    if (arg == "--help") {
      printHelp();
      exit(0);
    }
    if (arg == "--version") {
      printf("Quandary %s %s\n", QUANDARY_FULL_VERSION_STRING, QUANDARY_GIT_SHA);
      exit(0);
    }
  }

  if (argc < 2) {
    printHelp();
    exit(0);
  }

  args.config_filename = argv[1];

  // Validate config file exists and is readable
  std::ifstream test_file(args.config_filename);
  if (!test_file.good()) {
    fprintf(stderr, "\nERROR: Cannot open config file '%s'\n", args.config_filename.c_str());
    fprintf(stderr, "Please check that the file exists and is readable.\n\n");
    exit(1);
  }
  test_file.close();

  // Parse quiet mode and PETSc options flags
  std::string petsc_options;
  std::vector<std::string> unrecognized;
  for (int i=2; i<argc; i++) {
    std::string arg = argv[i];
    if (arg == "--quiet") {
      args.quietmode = true;
    } else if (arg == "--petsc-options") {
      if (i + 1 < argc) {
        petsc_options = argv[++i];
      } else {
        fprintf(stderr, "\nERROR: --petsc-options requires a quoted argument, e.g.\n");
        fprintf(stderr, "    --petsc-options \"-log_view -tao_view\"\n\n");
        exit(1);
      }
    } else {
      unrecognized.push_back(arg);
    }
  }

  // Reject unknown arguments rather than silently ignoring them
  if (!unrecognized.empty()) {
    fprintf(stderr, "\nERROR: Unrecognized argument(s):");
    for (const auto& arg : unrecognized) fprintf(stderr, " %s", arg.c_str());
    fprintf(stderr, "\n");
    fprintf(stderr, "Hint: pass ALL PETSc/SLEPc options together inside quotes, e.g.\n");
    fprintf(stderr, "    --petsc-options \"-vec_type kokkos -mat_type aijkokkos -log_view\"\n");
    fprintf(stderr, "Run 'quandary --help' for usage.\n\n");
    exit(1);
  }

  // Build PETSc argc/argv
  // Always include program name
  args.petsc_argv.push_back(argv[0]);

  // Parse PETSc options string into individual tokens
  if (!petsc_options.empty()) {
    std::istringstream iss(petsc_options);
    std::string token;
    while (iss >> token) {
      args.petsc_tokens.push_back(token);
    }

    for (const auto& token : args.petsc_tokens) {
      args.petsc_argv.push_back(const_cast<char*>(token.c_str()));
    }
  }

  args.petsc_argc = args.petsc_argv.size();

  return args;
}

double sigmoid(double width, double x){
  return 1.0 / ( 1.0 + exp(-width*x) );
}

double sigmoid_diff(double width, double x){
  return sigmoid(width, x) * (1.0 - sigmoid(width, x)) * width;
}

double getRampFactor(const double time, const double tstart, const double tstop, const double tramp){

    // double eps = 1e-4; // Cutoff for sigmoid ramp 
    // double steep = log(1./eps - 1.) * 2. / tramp; // steepness of sigmoid such that ramp(x) small for x < - tramp/2
    // printf("steep eval %f\n", steep);

    double rampfactor = 0.0;
    if (time <= tstart + tramp) { // ramp up
      // double center = tstart + tramp/2.0;
      // rampfactor = sigmoid(steep, time - center);
      rampfactor =  1.0/tramp * time - tstart/ tramp;
    }
    else if (tstart + tramp <= time && 
            time <= tstop - tramp) { // center
      rampfactor = 1.0;
    }
    else if (time >= tstop - tramp && time <= tstop) { // down
      // double center = tstop - tramp/2.0;
      // rampfactor = sigmoid(steep, -(time - center));
      // steep = 1842.048073;
      // steep = 1000.0;
      rampfactor =  -1.0/tramp * time + tstop / tramp;
    }

    // If ramp time is larger than total amount of time, turn off control:
    if (tstop < tstart + 2*tramp) rampfactor = 0.0;

    return rampfactor;
}

double getRampFactor_diff(const double time, const double tstart, const double tstop, const double tramp){

    // double eps = 1e-4; // Cutoff for sigmoid ramp 
    // double steep = log(1./eps - 1.) * 2. / tramp; // steepness of sigmoid such that ramp(x) small for x < - tramp/2
    // printf("steep der %f\n", steep);

    double dramp_dtstop= 0.0;
    if (time <= tstart + tramp) { // ramp up
      dramp_dtstop = 0.0;
    }
    else if (tstart + tramp <= time && 
            time <= tstop - tramp) { // center
      dramp_dtstop = 0.0;
    }
    else if (time >= tstop - tramp && time <= tstop) { // down
      // double center = tstop - tramp/2.0;
      // dramp_dtstop = sigmoid_diff(steep, -(time - center));
      // steep = 1842.048073;
      dramp_dtstop = 1.0/tramp;
    }
    
    // If ramp time is larger than total amount of time, turn off control:
    if (tstop < tstart + 2*tramp) dramp_dtstop= 0.0;

    return dramp_dtstop;
}


PetscInt getVecID(const PetscInt row, const PetscInt col, const PetscInt dim){
  return row + col * dim;  
} 


PetscInt mapEssToFull(const PetscInt i, const std::vector<size_t> &nlevels, const std::vector<size_t> &nessential){

  PetscInt id = 0;
  PetscInt index = i;
  for (size_t iosc = 0; iosc<nlevels.size()-1; iosc++){
    PetscInt postdim = 1;
    PetscInt postdim_ess = 1;
    for (size_t j = iosc+1; j<nlevels.size(); j++){
      postdim *= nlevels[j];
      postdim_ess *= nessential[j];
    }
    PetscInt iblock = index / postdim_ess;
    index = index % postdim_ess;
    // move id to that block
    id += iblock * postdim;  
  }
  // move to index in last block
  id += index;

  return id;
}

PetscInt mapFullToEss(const PetscInt i, const std::vector<size_t> &nlevels, const std::vector<size_t> &nessential){

  PetscInt id = 0;
  PetscInt index = i;
  for (size_t iosc = 0; iosc<nlevels.size(); iosc++){
    PetscInt postdim = 1;
    PetscInt postdim_ess = 1;
    for (size_t j = iosc+1; j<nlevels.size(); j++){
      postdim *= nlevels[j];
      postdim_ess *= nessential[j];
    }
    PetscInt iblock = index / postdim;
    index = index % postdim;
    if (iblock >= static_cast<PetscInt>(nessential[iosc])) return -1; // this row/col belongs to a guard level, no mapping defined. 
    // move id to that block
    id += iblock * postdim_ess;  
  }

  return id;
}



// void projectToEss(Vec state,const std::vector<int> &nlevels, const std::vector<int> &nessential){

//   /* Get dimensions */
//   int dim_rho = 1;
//   for (int i=0; i<nlevels.size(); i++){
//     dim_rho *=nlevels[i];
//   }

//   /* Get local ownership of the state */
//   PetscInt ilow, iupp;
//   VecGetOwnershipRange(state, &ilow, &iupp);

//   /* Iterate over rows of system matrix, check if it corresponds to an essential level, and if not, set this row and colum to zero */
//   int reID, imID;
//   for (int i=0; i<dim_rho; i++) {
//     // zero out row and column if this does not belong to an essential level
//     if (!isEssential(i, nlevels, nessential)) { 
//       for (int j=0; j<dim_rho; j++) {
//         // zero out row
//         reID = getIndexReal(getVecID(i,j,dim_rho));
//         imID = getIndexImag(getVecID(i,j,dim_rho));
//         if (ilow <= reID && reID < iupp) VecSetValue(state, reID, 0.0, INSERT_VALUES);
//         if (ilow <= imID && imID < iupp) VecSetValue(state, imID, 0.0, INSERT_VALUES);
//         // zero out colum
//         reID = getIndexReal(getVecID(j,i,dim_rho));
//         imID = getIndexImag(getVecID(j,i,dim_rho));
//         if (ilow <= reID && reID < iupp) VecSetValue(state, reID, 0.0, INSERT_VALUES);
//         if (ilow <= imID && imID < iupp) VecSetValue(state, imID, 0.0, INSERT_VALUES);
//       }
//     } 
//   }
//   VecAssemblyBegin(state);
//   VecAssemblyEnd(state);


// }

int isEssential(const int i, const std::vector<size_t> &nlevels, const std::vector<size_t> &nessential) {

  int isEss = 1;
  int index = i;
  for (size_t iosc = 0; iosc < nlevels.size(); iosc++){

    PetscInt postdim = 1;
    for (size_t j = iosc+1; j<nlevels.size(); j++){
      postdim *= nlevels[j];
    }
    int itest = (int) index / postdim;
    // test if essential for this oscillator
    if (itest >= static_cast<int>(nessential[iosc])) {
      isEss = 0;
      break;
    }
    index = index % postdim;
  }

  return isEss; 
}

int isGuardLevel(const int i, const std::vector<size_t> &nlevels, const std::vector<size_t> &nessential){
  int isGuard =  0;
  int index = i;
  for (size_t iosc = 0; iosc < nlevels.size(); iosc++){

    PetscInt postdim = 1;
    for (size_t j = iosc+1; j<nlevels.size(); j++){
      postdim *= nlevels[j];
    }
    int itest = (int) index / postdim;   // floor(i/n_post)
    // A guard levels is the very last energy level for this oscillator
    if (itest == static_cast<int>(nlevels[iosc]) - 1 && itest >= static_cast<int>(nessential[iosc])) { 
    // // A guard level is everything above nessential[iosc] for each oscillator
    // if (itest >= static_cast<int>(nessential[iosc])){ // itest = 0,1,2,3..., nessential = 2 typically
      isGuard = 1;
      break;
    }
    index = index % postdim;
  }

  return isGuard;
}

PetscErrorCode Ikron(const Mat A,const  int dimI, const double alpha, Mat *Out, InsertMode insert_mode){

    PetscInt ierr;
    PetscInt ncols;
    const PetscInt* cols; 
    const PetscScalar* Avals;
    PetscInt* shiftcols;
    PetscScalar* vals;
    PetscInt dimA;
    // PetscInt dimOut;
    // PetscInt nonzeroOut;
    PetscInt rowID;

    MatGetSize(A, &dimA, NULL);

    ierr = PetscMalloc1(dimA, &shiftcols); CHKERRQ(ierr);
    ierr = PetscMalloc1(dimA, &vals); CHKERRQ(ierr);

    /* Loop over dimension of I */
    for (PetscInt i = 0; i < dimI; i++){

        /* Set the diagonal block (i*dimA)::(i+1)*dimA */
        for (PetscInt j=0; j<dimA; j++){
            MatGetRow(A, j, &ncols, &cols, &Avals);
            rowID = i*dimA + j;
            for (int k=0; k<ncols; k++){
                shiftcols[k] = cols[k] + i*dimA;
                vals[k] = Avals[k] * alpha;
            }
            MatSetValues(*Out, 1, &rowID, ncols, shiftcols, vals, insert_mode);
            MatRestoreRow(A, j, &ncols, &cols, &Avals);
        }

    }
    // MatAssemblyBegin(*Out, MAT_FINAL_ASSEMBLY);
    // MatAssemblyEnd(*Out, MAT_FINAL_ASSEMBLY);

    PetscFree(shiftcols);
    PetscFree(vals);
    return 0;
}

PetscErrorCode kronI(const Mat A, const int dimI, const double alpha, Mat *Out, InsertMode insert_mode){
    
    PetscInt ierr;
    PetscInt dimA;
    const PetscInt* cols; 
    const PetscScalar* Avals;
    PetscInt rowid;
    PetscInt colid;
    PetscScalar insertval;
    // PetscInt dimOut;
    // PetscInt nonzeroOut;
    PetscInt ncols;
    // MatInfo Ainfo;
    MatGetSize(A, &dimA, NULL);

    ierr = PetscMalloc1(dimA, &cols); CHKERRQ(ierr);
    ierr = PetscMalloc1(dimA, &Avals);

    /* Loop over rows in A */
    for (PetscInt i = 0; i < dimA; i++){
        MatGetRow(A, i, &ncols, &cols, &Avals);

        /* Loop over non negative columns in row i */
        for (PetscInt j = 0; j < ncols; j++){
            //printf("A: row = %d, col = %d, val = %f\n", i, cols[j], Avals[j]);
            
            // dimI rows. global row indices: i, i+dimI
            for (PetscInt k=0; k<dimI; k++) {
               rowid = i*dimI + k;
               colid = cols[j]*dimI + k;
               insertval = Avals[j] * alpha;
               MatSetValues(*Out, 1, &rowid, 1, &colid, &insertval, insert_mode);
              //  printf("Setting %d,%d %f\n", rowid, colid, insertval);
            }
        }
        MatRestoreRow(A, i, &ncols, &cols, &Avals);
    }

    // MatAssemblyBegin(*Out, MAT_FINAL_ASSEMBLY);
    // MatAssemblyEnd(*Out, MAT_FINAL_ASSEMBLY);

    PetscFree(cols);
    PetscFree(Avals);

    return 0;
}



PetscErrorCode AkronB(const Mat A, const Mat B, const double alpha, Mat *Out, InsertMode insert_mode){
    PetscInt Adim1, Adim2, Bdim1, Bdim2;
    MatGetSize(A, &Adim1, &Adim2);
    MatGetSize(B, &Bdim1, &Bdim2);

    PetscInt ncolsA, ncolsB;
    const PetscInt *colsA, *colsB;
    const double *valsA, *valsB;
    // Iterate over rows of A 
    for (PetscInt irowA = 0; irowA < Adim1; irowA++){
        // Iterate over non-zero columns in this row of A
        MatGetRow(A, irowA, &ncolsA, &colsA, &valsA);
        for (PetscInt j=0; j<ncolsA; j++) {
            PetscInt icolA = colsA[j];
            PetscScalar valA = valsA[j];
            /* put a B-block at position (irowA*Bdim1, icolA*Bdim2): */
            // Iterate over rows of B 
            for (PetscInt irowB = 0; irowB < Bdim1; irowB++){
                // Iterate over non-zero columns in this B-row
                MatGetRow(B, irowB, &ncolsB, &colsB, &valsB);
                for (PetscInt k=0; k< ncolsB; k++) {
                    PetscInt icolB = colsB[k];
                    PetscScalar valB = valsB[k];
                    /* Insert values in Out */
                    PetscInt rowOut = irowA*Bdim1 + irowB;
                    PetscInt colOut = icolA*Bdim2 + icolB;
                    PetscScalar valOut = valA * valB * alpha; 
                    MatSetValue(*Out, rowOut, colOut, valOut, insert_mode);
                }
                MatRestoreRow(B, irowB, &ncolsB, &colsB, &valsB);
            }
        }   
        MatRestoreRow(A, irowA, &ncolsA, &colsA, &valsA);
    }  

  return 0;
}


PetscErrorCode MatIsAntiSymmetric(Mat A, PetscReal tol, PetscBool *flag) {
  
  int ierr; 

  /* Create B = -A */
  Mat B;
  ierr = MatConvert(A, MATSAME, MAT_INITIAL_MATRIX, &B); CHKERRQ(ierr);
  ierr = MatScale(B, -1.0); CHKERRQ(ierr);

  /* Test if B^T = A */
  ierr = MatIsTranspose(B, A, tol, flag); CHKERRQ(ierr);

  /* Cleanup */
  ierr = MatDestroy(&B); CHKERRQ(ierr);

  return ierr;
}



PetscErrorCode StateIsHermitian(Vec x, PetscReal tol, PetscBool *flag) {
  int ierr;
  PetscInt i, j;

  /* TODO: Either make this work in Petsc-parallel, or add error exit if this runs in parallel. */
  
  /* Get u and v from x */
  PetscInt dim;
  ierr = VecGetSize(x, &dim); CHKERRQ(ierr);
  dim = dim/2;
  Vec u, v;
  IS isu, isv;

  PetscInt dimis = dim;
  ierr = ISCreateStride(PETSC_COMM_WORLD, dimis, 0, 1, &isu); CHKERRQ(ierr);
  ierr = ISCreateStride(PETSC_COMM_WORLD, dimis, dimis, 1, &isv); CHKERRQ(ierr);
  ierr = VecGetSubVector(x, isu, &u); CHKERRQ(ierr);
  ierr = VecGetSubVector(x, isv, &v); CHKERRQ(ierr);

  /* Init flags*/
  *flag = PETSC_TRUE;

  /* Check for symmetric u and antisymmetric v */
  const double *u_array;
  const double *v_array;
  double u_diff, v_diff;
  ierr = VecGetArrayRead(u, &u_array); CHKERRQ(ierr);
  ierr = VecGetArrayRead(v, &v_array); CHKERRQ(ierr);
  PetscInt N = sqrt(dim);
  for (i=0; i<N; i++) {
    for (j=i; j<N; j++) {
      u_diff = u_array[i*N+j] - u_array[j*N+i];
      v_diff = v_array[i*N+j] + v_array[j*N+i];
      if (fabs(u_diff) > tol || fabs(v_diff) > tol ) {
        *flag = PETSC_FALSE;
        break;
      }
    }
  }

  ierr = VecRestoreArrayRead(u, &u_array);
  ierr = VecRestoreArrayRead(v, &v_array);
  ierr = VecRestoreSubVector(x, isu, &u);
  ierr = VecRestoreSubVector(x, isv, &v);
  ISDestroy(&isu);
  ISDestroy(&isv);

  return ierr;
}



PetscErrorCode StateHasTrace1(Vec x, PetscReal tol, PetscBool *flag) {

  int ierr;
  PetscInt i;

  /* Get u and v from x */
  PetscInt dim;
  ierr = VecGetSize(x, &dim); CHKERRQ(ierr);
  PetscInt dimis = dim/2;
  Vec u, v;
  IS isu, isv;
  ierr = ISCreateStride(PETSC_COMM_WORLD, dimis, 0, 1, &isu); CHKERRQ(ierr);
  ierr = ISCreateStride(PETSC_COMM_WORLD, dimis, dimis, 1, &isv); CHKERRQ(ierr);
  ierr = VecGetSubVector(x, isu, &u); CHKERRQ(ierr);
  ierr = VecGetSubVector(x, isv, &v); CHKERRQ(ierr);

  /* Init flags*/
  *flag = PETSC_FALSE;
  PetscBool u_hastrace1 = PETSC_FALSE;
  PetscBool v_hasdiag0  = PETSC_FALSE;

  /* Check if diagonal of u sums to 1, and diagonal elements of v are 0 */ 
  const double *u_array;
  const double *v_array;
  double u_sum = 0.0;
  double v_sum = 0.0;
  ierr = VecGetArrayRead(u, &u_array); CHKERRQ(ierr);
  ierr = VecGetArrayRead(v, &v_array); CHKERRQ(ierr);
  PetscInt N = sqrt(dimis);
  for (i=0; i<N; i++) {
    u_sum += u_array[i*N+i];
    v_sum += fabs(v_array[i*N+i]);
  }
  if ( fabs(u_sum - 1.0) < tol ) u_hastrace1 = PETSC_TRUE;
  if ( fabs(v_sum      ) < tol ) v_hasdiag0  = PETSC_TRUE;

  /* Restore vecs */
  ierr = VecRestoreArrayRead(u, &u_array);
  ierr = VecRestoreArrayRead(v, &v_array);
  ierr = VecRestoreSubVector(x, isu, &u);
  ierr = VecRestoreSubVector(x, isv, &v);

  /* Answer*/
  if (u_hastrace1 && v_hasdiag0) {
    *flag = PETSC_TRUE;
  }
  
  /* Destroy vector strides */
  ISDestroy(&isu);
  ISDestroy(&isv);


  return ierr;
}



PetscErrorCode SanityTests(Vec x, double time){

  /* Sanity check. Be careful: This is costly! */
  printf("Trace check %f ...\n", time);
  PetscBool check;
  double tol = 1e-10;
  StateIsHermitian(x, tol, &check);
  if (!check) {
    printf("WARNING at t=%f: rho is not hermitian!\n", time);
    printf("\n rho :\n");
    VecView(x, PETSC_VIEWER_STDOUT_WORLD);
    exit(1);
  }
  else printf("IsHermitian check passed.\n");
  StateHasTrace1(x, tol, &check);
  if (!check) {
    printf("WARNING at t=%f: Tr(rho) is NOT one!\n", time);
    printf("\n rho :\n");
    VecView(x, PETSC_VIEWER_STDOUT_WORLD);
    exit(1);
  }
  else printf("Trace1 check passed.\n");

  return 0;
}


int read_vector(const char *filename, double *var, int dim, bool quietmode, int skiplines, const std::string testheader) {

  FILE *file;
  int success = 0;

  file = fopen(filename, "r");

  if (file != NULL) {
    if (!quietmode) printf("Reading file %s, starting from line %d.\n", filename, skiplines+1);

    /* Scip first <skiplines> lines */
    char buffer[51]; // need one extra element because fscanf adds a '\0' at the end
    for (int ix = 0; ix < skiplines; ix++) {
      int ret = fscanf(file, "%50[^\n]%*c", buffer); // // NOTE: &buffer[50] is a pointer to buffer[50] (i.e. its last element)
      if (ret == EOF) {
        printf("ERROR: EOF reached while skipping lines in file %s.\n", filename);
        fclose(file);
        return success;
      }
      // printf("Skipping %d lines: %s \n:", skiplines, buffer);
    }

    // Test the header, if given, and set vals to zero if header doesn't match.
    if (testheader.size()>0) {
      if (!quietmode) printf("Compare to Header '%s': ", testheader.c_str());
      // read one (first) line
      int ret = fscanf(file, "%50[^\n]%*c", buffer); // NOTE: &buffer[50] is a pointer to buffer[50] (i.e. its last element)
      std::string header = buffer;
      // Compare to testheader, return if it doesn't match 
      if (ret==EOF || header.compare(0,testheader.size(),testheader) != 0) {
        // printf("Header not found: %s != %s\n", header.c_str(), testheader.c_str());
        printf("Header not found.\n");
        for (int ix = 0; ix < dim; ix++) var[ix] = 0.0;
        fclose(file);
        return success;
      } else {
        if (!quietmode) printf(" Header correct! Reading now.\n");
      }
    }
 
    // printf("Either matching header, or no header given. Now reading lines \n");

    /* Read <dim> lines from file */
    for (int ix = 0; ix < dim; ix++) {
      double myval = 0.0;
      // read the next line
      int ret = fscanf(file, "%lf", &myval); 
      // if end of file, set remaining vars to zero
      if (ret == EOF){ 
        for (int j = ix; j<dim; j++) var[j] = 0.0;
        break;
      } else { // otherwise, set the value
        var[ix] = myval;
      }
      success = 1;
    }
  } else {
    printf("ERROR: Can't open file %s\n", filename);
    exit(1);
  }

  fclose(file);
  return success;
}


/* Compute eigenvalues */
int getEigvals(const Mat A, const int neigvals, std::vector<double>& eigvals, std::vector<Vec>& eigvecs){

UNUSED(A);
UNUSED(neigvals);
UNUSED(eigvals);
UNUSED(eigvecs);

int nconv = 0;
#ifdef WITH_SLEPC

  /* Create Slepc's eigensolver */
  EPS eigensolver;       
  EPSCreate(PETSC_COMM_WORLD, &eigensolver);
  EPSSetOperators(eigensolver, A, NULL);
  EPSSetProblemType(eigensolver, EPS_NHEP);
  EPSSetFromOptions(eigensolver);

  /* Number of requested eigenvalues */
  EPSSetDimensions(eigensolver,neigvals,PETSC_DEFAULT,PETSC_DEFAULT);

  // Solve eigenvalue problem
  int ierr = EPSSolve(eigensolver); CHKERRQ(ierr);

  /* Get information about convergence */
  int its, nev, maxit;
  EPSType type;
  double tol;
  EPSGetIterationNumber(eigensolver,&its);
  EPSGetType(eigensolver,&type);
  EPSGetDimensions(eigensolver,&nev,NULL,NULL);
  EPSGetTolerances(eigensolver,&tol,&maxit);
  EPSGetConverged(eigensolver, &nconv );

  PetscPrintf(PETSC_COMM_WORLD," Solution method: %s\n",type);
  PetscPrintf(PETSC_COMM_WORLD," Number of requested eigenpairs: %D\n",nev);
  PetscPrintf(PETSC_COMM_WORLD," Number of iterations taken: %D / %D\n",its, maxit);
  PetscPrintf(PETSC_COMM_WORLD," Stopping condition: tol=%.4g\n",(double)tol);
  PetscPrintf(PETSC_COMM_WORLD," Number of converged eigenpairs: %D\n\n",nconv);

  /* Allocate eigenvectors */
  Vec eigvec;
  MatCreateVecs(A, &eigvec, NULL);

  // Get the result
  double kr, ki, error;
  // printf("Eigenvalues: \n");
  for (int j=0; j<nconv; j++) {
      EPSGetEigenpair( eigensolver, j, &kr, &ki, eigvec, NULL);
      EPSComputeError( eigensolver, j, EPS_ERROR_RELATIVE, &error );
      // printf("%f + i%f (err %f)\n", kr, ki, error);

      /* Store the eigenpair */
      eigvals.push_back(kr);
      eigvecs.push_back(eigvec);
      if (ki != 0.0) printf("Warning: eigenvalue imaginary! : %f", ki);
  }
  // printf("\n");
  // EPSView(eigensolver, PETSC_VIEWER_STDOUT_WORLD);

  /* Clean up*/
  EPSDestroy(&eigensolver);
#endif
  return nconv;
}

// test if A+iB is a unitary matrix: (A+iB)^\dag (A+iB) = I!
bool isUnitary(const Mat V_re, const Mat V_im){
  Mat C, D;
  double norm;
  bool isunitary = true;

  // test: C=V_re^T V_re + Vim^TVim should be the identity!
  MatTransposeMatMult(V_re, V_re, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &C);
  MatTransposeMatMult(V_im, V_im, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &D);
  MatAXPY(C, 1.0, D, DIFFERENT_NONZERO_PATTERN); 
  MatShift(C, -1.0);
  MatNorm(C, NORM_FROBENIUS, &norm);
  if (norm > 1e-12) {
    printf("Unitary Test: V_re^TVre+Vim^TVim is not the identity! %1.14e\n", norm);
    // MatView(C, NULL);
    isunitary = false;
  } 
  MatDestroy(&C);
  MatDestroy(&D);

  // test: C=V_re^T V_im - Vre^TVim should be zero!
  MatTransposeMatMult(V_re, V_im, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &C);
  MatTransposeMatMult(V_im, V_re, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &D);
  MatAXPY(C, -1.0, D, DIFFERENT_NONZERO_PATTERN); 
  MatNorm(C, NORM_FROBENIUS, &norm);
  if (norm > 1e-12) {
    printf("Unitary Test: Vre^TVim - Vim^TVre is not zero! %1.14e\n", norm);
    // MatView(C,NULL);
    isunitary = false;
  }
  MatDestroy(&C);
  MatDestroy(&D);

  return isunitary;
}


int reconstructMatrixFromEigenComplex(const Vec& eigvals_re, const Vec& eigvals_im, const Mat& Evecs_re, const Mat& Evecs_im, Mat& Aout_re, Mat& Aout_im, const double do_log_frechetmean, const Mat& Atest_re, const Mat& Atest_im){
// Compute A_out = Evecs * diag(evals) * Evecs^dagger, or the log thereof 
// A_out_re = V_re * (D_re V_re^T + D_im V_im^T) - V_im * (D_im V_re^T - D_re V_im^T)
// A_out_im = V_im * (D_re V_re^T + D_im V_im^T) + V_re * (D_im V_re^T - D_re V_im^T)

  PetscInt dim;
  MatGetSize(Evecs_re, &dim, NULL);

  MatDuplicate(Evecs_re, MAT_DO_NOT_COPY_VALUES, &Aout_re);
  MatDuplicate(Evecs_im, MAT_DO_NOT_COPY_VALUES, &Aout_im);
  MatZeroEntries(Aout_re);
  MatZeroEntries(Aout_im);

  // Get array pointers from eigenvalue vectors
  const PetscScalar* eigvals_re_ptr;
  const PetscScalar* eigvals_im_ptr;
  VecGetArrayRead(eigvals_re, &eigvals_re_ptr);
  VecGetArrayRead(eigvals_im, &eigvals_im_ptr);

  // First compute D*V^dagger, for V=Evecs, and D=diag(evals) or D=log(diag(evals))
  // LVT_1 = D_re V_re^T + D_im V_im^T
  // LVT_2 = D_im V_re^T - D_re V_im^T
  Mat VreT, VimT;
  MatTranspose(Evecs_re, MAT_INITIAL_MATRIX, &VreT);
  MatTranspose(Evecs_im, MAT_INITIAL_MATRIX, &VimT);
  Mat LVT_1, LVT_2;
  MatDuplicate(VreT, MAT_DO_NOT_COPY_VALUES, &LVT_1);
  MatDuplicate(VreT, MAT_DO_NOT_COPY_VALUES, &LVT_2);
  for (size_t row=0; row<dim; row++){
    // scale each row by the diagonal matrix D
    double diag_re = eigvals_re_ptr[row]; // for reconstruction of A
    double diag_im = eigvals_im_ptr[row];
    if (do_log_frechetmean > -10000.0) { // for reconstruction of log(A), compute log of d = diag_re + i diag_im. 
      double phi = atan2(diag_im, diag_re);
      phi = wrapToPi(phi - do_log_frechetmean);
      diag_re = 0.0;
      diag_im = phi;
    }
    for (size_t col=0; col<dim; col++){
      double val_re, val_im;
      MatGetValue(VreT, row, col, &val_re);
      MatGetValue(VimT, row, col, &val_im);

      MatSetValue(LVT_1, row, col, diag_re * val_re + diag_im * val_im, INSERT_VALUES);
      MatSetValue(LVT_2, row, col, diag_im * val_re - diag_re * val_im, INSERT_VALUES);
    }
  }
  MatAssemblyBegin(LVT_1, MAT_FINAL_ASSEMBLY); 
  MatAssemblyEnd(LVT_1, MAT_FINAL_ASSEMBLY);
  MatAssemblyBegin(LVT_2, MAT_FINAL_ASSEMBLY); 
  MatAssemblyEnd(LVT_2, MAT_FINAL_ASSEMBLY);

  // Release array pointers
  VecRestoreArrayRead(eigvals_re, &eigvals_re_ptr);
  VecRestoreArrayRead(eigvals_im, &eigvals_im_ptr);

  // printf("log(diag) @ Evecs: \n");
  // MatView(LVT_1, NULL);
  // MatView(LVT_2, NULL);

  // Now compute Aout_re and Aout_im
  // A_test_re = V_re * LVT_1 - V_im * LVT_2
  // A_test_im = V_im * LVT_1 + V_re * LVT_2
  Mat temp_re, temp_im;
  MatMatMult(Evecs_re, LVT_1, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &temp_re);
  MatMatMult(Evecs_im, LVT_2, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &temp_im);
  MatAXPY(Aout_re, 1.0, temp_re, DIFFERENT_NONZERO_PATTERN);
  MatAXPY(Aout_re, -1.0, temp_im, DIFFERENT_NONZERO_PATTERN);
  MatDestroy(&temp_re);
  MatDestroy(&temp_im);
  MatMatMult(Evecs_im, LVT_1, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &temp_re);
  MatMatMult(Evecs_re, LVT_2, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &temp_im);
  MatAXPY(Aout_im, 1.0, temp_re, DIFFERENT_NONZERO_PATTERN);
  MatAXPY(Aout_im, 1.0, temp_im, DIFFERENT_NONZERO_PATTERN);
  MatDestroy(&temp_re);
  MatDestroy(&temp_im);
  
  // Test the reconstruction if requested
  if (Atest_re != NULL && Atest_im != NULL){
    Mat A_diff_re, A_diff_im;
    MatDuplicate(Atest_re, MAT_COPY_VALUES, &A_diff_re);
    MatDuplicate(Atest_im, MAT_COPY_VALUES, &A_diff_im);
    MatAXPY(A_diff_re, -1.0, Aout_re, SAME_NONZERO_PATTERN);
    MatAXPY(A_diff_im, -1.0, Aout_im, SAME_NONZERO_PATTERN);
    double norm_re, norm_im;
    MatNorm(A_diff_re, NORM_FROBENIUS, &norm_re);
    MatNorm(A_diff_im, NORM_FROBENIUS, &norm_im);
    // if (do_log)
    //   printf("Reconstruction test of log(A): ||log(A) - log(A)_test||_F = %1.14e + i*%1.14e\n", norm_re, norm_im);
    // else
      // printf("Reconstruction test: ||A - A_test||_F = %1.14e + i*%1.14e\n", norm_re, norm_im);
    if (norm_re > 1e-6 || norm_im > 1e-6){
      printf("Error: Reconstruction from eigen decomposition failed! norm = %1.14e + i*%1.14e\n", norm_re, norm_im);
      // exit(1);
      return 1;
    }
    MatDestroy(&A_diff_re);
    MatDestroy(&A_diff_im);
  }

  // Cleanup
  MatDestroy(&VreT);
  MatDestroy(&VimT);
  MatDestroy(&LVT_1);
  MatDestroy(&LVT_2);

  return 0;
}

// computeMatrixLogTaylor(UdagV_re, UdagV_im, logUdagV_re, logUdagV_im);
double computeMatrixLogTaylor(const Mat& A_re, const Mat& A_im, Mat& logA_re, Mat& logA_im){
  PetscInt dim;
  MatGetSize(A_re, &dim, NULL);

  // Initialize logA_re and logA_im to zero
  MatDuplicate(A_re, MAT_DO_NOT_COPY_VALUES, &logA_re);
  MatDuplicate(A_im, MAT_DO_NOT_COPY_VALUES, &logA_im);
  MatZeroEntries(logA_re);
  MatZeroEntries(logA_im);

  // Compute log(A) = - sum_{n=1}^\infty (I - A)^n / n
  Mat I_minus_A_re, I_minus_A_im;
  MatDuplicate(A_re, MAT_COPY_VALUES, &I_minus_A_re);
  MatDuplicate(A_im, MAT_COPY_VALUES, &I_minus_A_im);
  MatScale(I_minus_A_re, -1.0); // -A_re
  MatScale(I_minus_A_im, -1.0); // -A_im
  MatShift(I_minus_A_re, 1.0); // I - A_re

  // Test norm of I_minus_A
  double Anorm_re, Anorm_im;
  MatNorm(I_minus_A_re, NORM_FROBENIUS, &Anorm_re);
  MatNorm(I_minus_A_im, NORM_FROBENIUS, &Anorm_im);
  if (Anorm_re >= 1.0 || Anorm_im >= 1.0){
    printf("ERROR for Log with Taylor: Norm of I - A is >= 1 (%1.14e + i*%1.14e). Taylor expansion may not converge!\n", Anorm_re, Anorm_im);
    exit(1);
  }

  // Now do the Taylor expansion
  Mat term_re, term_im;
  // First term: I-A
  MatDuplicate(I_minus_A_re, MAT_COPY_VALUES, &term_re); // = I-A_re
  MatDuplicate(I_minus_A_im, MAT_COPY_VALUES, &term_im); // =  -A_im
  MatAXPY(logA_re, -1.0, term_re, DIFFERENT_NONZERO_PATTERN);
  MatAXPY(logA_im, -1.0, term_im, DIFFERENT_NONZERO_PATTERN);
  // Higher order terms
  int max_terms = 1000;
  double tol = 1e-12;
  double err_est = 0.0;
  for (int n=2; n<=max_terms; n++){
    // Update log_A += -term_new / n where term_new = term * (I - A)
    //  real part of term * (I-A) is  term_re*I_minus_A_re - term_im*I_minus_A_im
    // imaginary part of term * (I-A) is  term_im*I_minus_A_re + term_re*I_minus_A_im  
    Mat term_new_re, term_new_im, tmp;
    MatMatMult(term_re, I_minus_A_re, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &term_new_re);
    MatMatMult(term_im, I_minus_A_im, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &tmp);
    MatAXPY(term_new_re, -1.0, tmp, DIFFERENT_NONZERO_PATTERN); // term_new_re = term_re*I_minus_A_re - term_im*I_minus_A_im
    MatDestroy(&tmp);
    // Update logA_re 
    MatAXPY(logA_re, -1.0/n, term_new_re, DIFFERENT_NONZERO_PATTERN);

    MatMatMult(term_im, I_minus_A_re, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &term_new_im);
    MatMatMult(term_re, I_minus_A_im, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &tmp);
    MatAXPY(term_new_im, 1.0, tmp, DIFFERENT_NONZERO_PATTERN); // term_new_im = term_im*I_minus_A_re + term_re*I_minus_A_im
    MatDestroy(&tmp);
    // Update logA_im
    MatAXPY(logA_im, -1.0/n, term_new_im, DIFFERENT_NONZERO_PATTERN);

    // Update term 
    MatCopy(term_new_re, term_re, DIFFERENT_NONZERO_PATTERN);
    MatCopy(term_new_im, term_im, DIFFERENT_NONZERO_PATTERN);
    MatDestroy(&term_new_re);
    MatDestroy(&term_new_im);

    // Check convergence by norm of term / n
    double norm_re, norm_im;
    MatNorm(term_re, NORM_FROBENIUS, &norm_re);
    MatNorm(term_im, NORM_FROBENIUS, &norm_im);
    err_est = sqrt( (norm_re/n)*(norm_re/n) + (norm_im/n)*(norm_im/n) );
    if (norm_re/n < tol && norm_im/n < tol){
      printf("Matrix log converged after %d terms.\n", n);
      break;  
    }
  }

  // Ceanup
  MatDestroy(&I_minus_A_re);
  MatDestroy(&I_minus_A_im);
  MatDestroy(&term_re);
  MatDestroy(&term_im);


  return err_est;
}
std::string toLower(std::string str) {
  std::transform(str.begin(), str.end(), str.begin(), ::tolower);
  return str;
}

bool hasSuffix(const std::string& str, const std::string& suffix) {
  return str.size() >= suffix.size() &&
    str.compare(str.size() - suffix.size(), suffix.size(), suffix) == 0;
}


// ############### NEW EIGENDECOMPOSITION 
int getEigendecompositionComplex(Mat C_re, Mat C_im, Vec eigvals_re, Vec eigvals_im, Mat eigvecs_re, Mat eigvecs_im) {

    /* Reset */
    MatZeroEntries(eigvecs_re);
    MatZeroEntries(eigvecs_im);
    VecZeroEntries(eigvals_re);
    VecZeroEntries(eigvals_im);

    // Get dimension of C
    PetscInt n;
    MatGetSize(C_re, &n, NULL);

    /*************/
    /* Solve eigenvalue problem of the larger real-valued matrix M = [Re(C) -Im(C); Im(C) Re(C)] */ 
    /*************/

    // Set up the larger real-valued matrix M = [Re(C) -Im(C); Im(C) Re(C)] as a MatShell
    Mat M;
    MatShellCtx_ComplexEig ctx;
    ctx.C_re = C_re;
    ctx.C_im = C_im;
    ctx.n = n;
    MatCreateVecs(C_re, NULL, &ctx.tmp_re);
    MatCreateVecs(C_re, NULL, &ctx.tmp_im);

    MatCreateShell(PETSC_COMM_WORLD, PETSC_DECIDE, PETSC_DECIDE, 2*n, 2*n, &ctx, &M);
    MatShellSetOperation(M, MATOP_MULT, (void(*)(void))MatMultShell_M);

    // Set up the eigenproblem solver for M
    int neigvals = 2*n; // number of eigenvalues to compute
    EPS eps;
    EPSCreate(PETSC_COMM_WORLD, &eps);
    EPSSetOperators(eps, M, NULL);
    EPSSetProblemType(eps, EPS_NHEP); // non-Hermitian eigenvalue problem
    EPSSetTolerances(eps, 1e-9, 1000);
    EPSSetFromOptions(eps);
    EPSSetDimensions(eps, neigvals, PETSC_DEFAULT, PETSC_DEFAULT);

    // Solve the eigenproblem for M
    EPSSolve(eps);
    PetscInt numConv;;
    EPSGetConverged(eps, &numConv);
    if (numConv < neigvals) {
        printf("ERROR: Only %d eigenvalues converged out of %d requested.\n", numConv, neigvals);
        return -1;
    }
    // printf("Got %d converged eigenvalues for the real matrix M.\n", numConv);

    // Retrieve store the eigenvalues of M
    Vec evalsM_real, evalsM_imag;
    MatCreateVecs(M, NULL, &evalsM_real);
    MatCreateVecs(M, NULL, &evalsM_imag);
    for (PetscInt i = 0; i < numConv && i < 2*n; i++) {
        // printf("Retrieving eigenvalue %d of M...\n", (int)i);
        PetscScalar kr, ki;
        EPSGetEigenvalue(eps, i, &kr, &ki);
        VecSetValue(evalsM_real, i, kr, INSERT_VALUES);
        VecSetValue(evalsM_imag, i, ki, INSERT_VALUES);
    }
    VecAssemblyBegin(evalsM_real); VecAssemblyEnd(evalsM_real);
    VecAssemblyBegin(evalsM_imag); VecAssemblyEnd(evalsM_imag);

    // printf("Here are the eigenvalues of M:\n");
    // printComplexVector(evalsM_real, evalsM_imag);

    /*************/
    /* Sort eigenvalues of M into distinct groups */ 
    /*************/

    auto roundKey = [](double x) -> long long {
        double tol = 1e-10; // tolerance for grouping eigenvalues
        return llround(x / tol); // multiplies by 1/tol and rounds to the nearest integer
    };
    struct Key {
        long long re;
        long long im;
        bool operator<(const Key& other) const {
            if (re != other.re) return re < other.re;
            return im < other.im;
        }
    };

    // Group eigenvalues of M by (Re, Im)
    std::map<Key, std::vector<PetscInt>> groups;
    for (PetscInt k = 0; k < 2*n; k++) {
        PetscScalar lam_re, lam_im;
        VecGetValues(evalsM_real, 1, &k, &lam_re);
        VecGetValues(evalsM_imag, 1, &k, &lam_im);
        Key key{roundKey((double)lam_re), roundKey((double)lam_im)};
        groups[key].push_back(k);
    }

    // // print out all the groups:
    // printf("Eigenvalue groups of M:\n");
    // for (const auto& entry : groups) {
    //     const std::vector<PetscInt>& ids = entry.second;
    //     if (ids.empty()) {
    //         printf("Empty group\n");
    //         continue;
    //     }
    //     PetscScalar lam_re, lam_im;
    //     VecGetValues(evalsM_real, 1, &ids[0], &lam_re);
    //     VecGetValues(evalsM_imag, 1, &ids[0], &lam_im);
    //     printf("Group (Re, Im) = (%f, %f) with %d eigenvalues\n", (double)lam_re, (double)lam_im, (int)ids.size());
    // }

    /*************/
    /* Set eigenvalues and vectors of C from those of M  */ 
    /*************/

    double tol_vtest = 1e-3; // tolerance for zero checks
    double tol_qr = 1e-9;

    Vec z_re, z_im;
    MatCreateVecs(M, NULL, &z_re);
    MatCreateVecs(M, NULL, &z_im);
 
    // Reset counter of eigenvalues of C found so far
    int eigCount = 0;

    // Iterate over groups of distinct eigenvalues of M 
    for (const auto& entry : groups) {
        const std::vector<PetscInt>& ids = entry.second;
        if (ids.empty()) {
            printf("Skipping empty group. SHOULD NEVER HAPPEN!?\n");
            continue;
        }
        // printf("Processing group with %d eigenvalues of M: ", (int)ids.size());
        // for (PetscInt idx : ids) {
        //     printf(" %d ", (int)idx);
        // }
        // printf("\n");
        
        // Build Vtest columns and orthonormalize with modified Gram-Schmidt
        std::vector<std::pair<std::vector<double>, std::vector<double>>> basis;
        for (PetscInt idx : ids) {
            // Get an eigenvector of M corresponding to this eigenvalue
            EPSGetEigenvector(eps, idx, z_re, z_im);  

            // Compute vtest = z^top + i * z^bottom
            std::vector<double> v_re(n, 0.0);
            std::vector<double> v_im(n, 0.0);
            const PetscScalar *z_re_array, *z_im_array;
            VecGetArrayRead(z_re, &z_re_array);
            VecGetArrayRead(z_im, &z_im_array);
            for (PetscInt i = 0; i < n; i++) {
                PetscInt top = i;
                PetscInt bot = i + n;
                v_re[i] = z_re_array[top] - z_im_array[bot];
                v_im[i] = z_im_array[top] + z_re_array[bot];
            }
            VecRestoreArrayRead(z_re, &z_re_array);
            VecRestoreArrayRead(z_im, &z_im_array);

            // Normalize vtest or set to zero otherwise if it is small
            double nrm = complexNorm(v_re, v_im);
            if (nrm <= tol_vtest) {
              for (PetscInt i = 0; i < n; i++) {
                  v_re[i] = 0.0;
                  v_im[i] = 0.0;
              }
            } else {
              for (PetscInt i = 0; i < n; i++) {
                  v_re[i] /= nrm;
                  v_im[i] /= nrm;
              }
            }

            // Orthonormalize to other vectors in this basis using modified Gram-Schmidt
            for (const auto& q : basis) {
                double dot_re = 0.0, dot_im = 0.0;
                complexDot(q.first, q.second, v_re, v_im, dot_re, dot_im);
                for (PetscInt i = 0; i < n; i++) {
                    double q_re = q.first[i];
                    double q_im = q.second[i];
                    v_re[i] -= dot_re * q_re - dot_im * q_im;
                    v_im[i] -= dot_re * q_im + dot_im * q_re;
                }
            }

            // Normalize again and add to basis if not zero
            nrm = complexNorm(v_re, v_im);
            if (nrm > tol_qr) {
                for (PetscInt i = 0; i < n; i++) {
                    v_re[i] /= nrm;
                    v_im[i] /= nrm;
                }
                basis.emplace_back(std::move(v_re), std::move(v_im));
            }
        }

        // Store basis vectors and eigenvalue in this group for C
        for (const auto& q : basis) {
            if (eigCount >= n) {
                break;
            }
            PetscScalar lam_re, lam_im;
            VecGetValues(evalsM_real, 1, &ids[0], &lam_re);
            VecGetValues(evalsM_imag, 1, &ids[0], &lam_im);
            VecSetValue(eigvals_re, eigCount, lam_re, INSERT_VALUES);
            VecSetValue(eigvals_im, eigCount, lam_im, INSERT_VALUES);
            for (PetscInt i = 0; i < n; i++) {
                MatSetValue(eigvecs_re, i, eigCount, q.first[i], INSERT_VALUES);
                MatSetValue(eigvecs_im, i, eigCount, q.second[i], INSERT_VALUES);
            }
            eigCount++;
        }
        if (eigCount >= n) {
            break;
        }
    }

    VecAssemblyBegin(eigvals_re); VecAssemblyEnd(eigvals_re);
    VecAssemblyBegin(eigvals_im); VecAssemblyEnd(eigvals_im);
    MatAssemblyBegin(eigvecs_re, MAT_FINAL_ASSEMBLY); MatAssemblyEnd(eigvecs_re, MAT_FINAL_ASSEMBLY);
    MatAssemblyBegin(eigvecs_im, MAT_FINAL_ASSEMBLY); MatAssemblyEnd(eigvecs_im, MAT_FINAL_ASSEMBLY);

    VecDestroy(&z_re);
    VecDestroy(&z_im);

    VecDestroy(&evalsM_real);
    VecDestroy(&evalsM_imag);

    EPSDestroy(&eps);
    VecDestroy(&ctx.tmp_re);
    VecDestroy(&ctx.tmp_im);
    MatDestroy(&M);

    return eigCount;
}

int testEigendecompositionComplex(Mat C_re, Mat C_im, Vec eigvals_re, Vec eigvals_im, Mat eigvecs_re, Mat eigvecs_im) {
    PetscInt n;
    MatGetSize(C_re, &n, NULL);
    int ierr = 0;

    Vec v_re, v_im;
    Vec Cv_re, Cv_im;
    MatCreateVecs(eigvecs_re, NULL, &v_re);
    MatCreateVecs(eigvecs_im, NULL, &v_im);
    MatCreateVecs(C_re, NULL, &Cv_re);
    MatCreateVecs(C_im, NULL, &Cv_im);

    for (PetscInt k = 0; k < n; k++) {
        // Get eigenvalue and eigenvector
        PetscScalar lambda_re, lambda_im;
        VecGetValues(eigvals_re, 1, &k, &lambda_re);
        VecGetValues(eigvals_im, 1, &k, &lambda_im);
        MatGetColumnVector(eigvecs_re, v_re, k);
        MatGetColumnVector(eigvecs_im, v_im, k);

        /* TEST whether C * v = lambda * v for each eigenpair */

        // Compute C * v = (C_re*v_re - C_im*v_im) + i(C_re*v_im + C_im*v_re)
        MatMult(C_im, v_im, Cv_re);  // Cv_re = Im(C) * v_im
        VecScale(Cv_re, -1.0); // Cv_re = -Im(C) * v_im
        MatMultAdd(C_re, v_re, Cv_re, Cv_re); // Cv_re += Re(C) * v_re
        MatMult(C_re, v_im, Cv_im); // Cv_im = Re(C) * v_im
        MatMultAdd(C_im, v_re, Cv_im, Cv_im); // Cv_im += Im(C) * v_re
        // Substract lambda * v and test if zero. 
        for (PetscInt i = 0; i < n; i++) {
            PetscScalar vre, vim;
            PetscScalar diff_re, diff_im;
            VecGetValues(v_re, 1, &i, &vre);
            VecGetValues(v_im, 1, &i, &vim);
            VecGetValues(Cv_re, 1, &i, &diff_re);
            VecGetValues(Cv_im, 1, &i, &diff_im);
            diff_re -= lambda_re * vre - lambda_im * vim;
            diff_im -= lambda_re * vim + lambda_im * vre;
            if (fabs((double)diff_re) > 1e-6 || fabs((double)diff_im) > 1e-6) {
                printf("Eigenpair %d failed the test: C*v != lambda*v\n", (int)k);
                ierr++;
            }
        }

        /* TEST whether norm of v is 1 */
        PetscReal norm_re, norm_im;
        VecNorm(v_re, NORM_2, &norm_re);
        VecNorm(v_im, NORM_2, &norm_im);
        double norm_v = sqrt(norm_re*norm_re + norm_im*norm_im);
        if (fabs(norm_v - 1.0) > 1e-6) {
            printf("Eigenvector %d is not normalized (norm = %f)\n", (int)k, norm_v);
            ierr++;
        }

        /* TEST orghogonality of v to all other eigenvectors */
        for (PetscInt j=0; j<n; j++) {
            if (j == k) continue;
            Vec vj_re, vj_im;
            MatCreateVecs(eigvecs_re, NULL, &vj_re);
            MatCreateVecs(eigvecs_im, NULL, &vj_im);
            MatGetColumnVector(eigvecs_re, vj_re, j);
            MatGetColumnVector(eigvecs_im, vj_im, j);
            // Compute dot product <v_j, v_k> = vj_re^T * vk_re + vj_im^T * vk_im + i(vj_re^T * vk_im - vj_im^T * vk_re)
            double dot_re1, dot_im1, dot_re2, dot_im2;
            VecDot(vj_re, v_re, &dot_re1);
            VecDot(vj_im, v_im, &dot_re2);
            VecDot(vj_re, v_im, &dot_im1);
            VecDot(vj_im, v_re, &dot_im2);
            double dot_re = dot_re1 + dot_re2;
            double dot_im = dot_im1 - dot_im2;
            if (fabs(dot_re) > 1e-5 || fabs(dot_im) > 1e-5) {
                printf("Eigenvectors %d and %d are not orthogonal (dot = %1.8e + %1.8ei)\n", k, j, dot_re, dot_im);
                ierr++;
            }
            VecDestroy(&vj_re);
            VecDestroy(&vj_im);
        }
    }
    VecDestroy(&v_re);
    VecDestroy(&v_im);
    VecDestroy(&Cv_re);
    VecDestroy(&Cv_im);
    return ierr;
}

PetscErrorCode MatMultShell_M(Mat M, Vec x, Vec y) {
    MatShellCtx_ComplexEig *ctx = nullptr;
    MatShellGetContext(M, (void**)&ctx);
    PetscInt n = ctx->n;

    // Build index sets for top/bottom and split x/y into views
    IS is_top, is_bot;
    ISCreateStride(PETSC_COMM_SELF, n, 0, 1, &is_top);
    ISCreateStride(PETSC_COMM_SELF, n, n, 1, &is_bot);
    Vec x_top, x_bot, y_top, y_bot;
    VecGetSubVector(x, is_top, &x_top);
    VecGetSubVector(x, is_bot, &x_bot);
    VecGetSubVector(y, is_top, &y_top);
    VecGetSubVector(y, is_bot, &y_bot);

    // y_top = Re(C)*x_top - Im(C)*x_bot
    MatMult(ctx->C_re, x_top, y_top);
    MatMult(ctx->C_im, x_bot, ctx->tmp_re);
    VecAXPY(y_top, -1.0, ctx->tmp_re);

    // y_bot = Im(C)*x_top + Re(C)*x_bot
    MatMult(ctx->C_im, x_top, y_bot);
    MatMult(ctx->C_re, x_bot, ctx->tmp_im);
    VecAXPY(y_bot, 1.0, ctx->tmp_im);

    VecRestoreSubVector(x, is_top, &x_top);
    VecRestoreSubVector(x, is_bot, &x_bot);
    VecRestoreSubVector(y, is_top, &y_top);
    VecRestoreSubVector(y, is_bot, &y_bot);
    ISDestroy(&is_top);
    ISDestroy(&is_bot);

    return 0;
};


void RandomizedRangeFinder(const Mat A, const int ncut, const int nextra, bool use_positive_evals, bool quietmode, MPI_Comm comm_samples, Mat* U_out, Vec* lambda_out){
  // Sample a random matrix Omega
  // Apply A on each column of Q -> Y = A * Omega
  // Find basis with economy SVD and take top-k left singular vectors
  //   -> U,S,V = SVD(Y), Q = U[:,1:k]
  // Solve B * (Q' * Omega) = (Q' * Y) for B: least squares problem 
  //   -> B = lstsq( (Q.T*Omega).T, (Q.T*Y).T ).T
  // Eigenvalue decomposition of B -> B = V Lambda V'
  // Project: U = Q * V
  //  -> A \approx U * Lambda * U'
  //  -> grad_proj = U * Lambda^{-1} * U' * grad
  // Returns Mat U and Vec Lambda

  PetscInt n;
  MatGetSize(A, &n, NULL);

  int mpisize_samples;
  int mpirank_samples;
  int mpirank_world;
  MPI_Comm_size(comm_samples, &mpisize_samples);
  MPI_Comm_rank(comm_samples, &mpirank_samples);
  MPI_Comm_rank(MPI_COMM_WORLD, &mpirank_world);

  // Sanity check: each comm_samples rank independently calls MatMult(A,...) on its own
  // subset of columns. That is only well-defined if A itself is not spatially distributed
  // across those same ranks (otherwise MatMult is a collective op mixing unrelated columns).
  MPI_Comm comm_A;
  PetscObjectGetComm((PetscObject)A, &comm_A);
  int mpisize_A;
  MPI_Comm_size(comm_A, &mpisize_A);
  if (mpisize_samples > 1 && mpisize_A > 1) {
    printf("ERROR: RandomizedRangeFinder sample-parallelism (comm_samples, size=%d) requires A to live on a single-rank communicator (got size=%d). Otherwise MatMult mixes columns across ranks.\n", mpisize_samples, mpisize_A);
    exit(1);
  }

  Mat Omega, Y, Q;
  SVD svd;
  PetscInt nconv;
  Mat QtOmega, QtY, B, U;
  EPS eps;
  PetscScalar *lambda;
  PetscRandom rctx;
  
  /* Sample random matrix Omega (n x ncut+nextra) */
  PetscInt nsample = ncut + nextra;
  MatCreateDense(PETSC_COMM_WORLD, PETSC_DECIDE, PETSC_DECIDE, n, nsample, NULL, &Omega);
  PetscRandomCreate(PETSC_COMM_WORLD, &rctx);
  PetscRandomSetFromOptions(rctx);
  // Seed must vary across ranks (comm_samples in particular), otherwise different
  // processes draw from identical RNG state and Omega gets correlated row-blocks.
  PetscRandomSetSeed(rctx, 42 + (unsigned long)mpirank_world);
  PetscRandomSeed(rctx);
  MatSetRandom(Omega, rctx);
  MatSetUp(Omega);
  MatAssemblyBegin(Omega, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(Omega, MAT_FINAL_ASSEMBLY);

  /* Apply matrix-vector product Y = A * Omega */
  MatDuplicate(Omega, MAT_DO_NOT_COPY_VALUES, &Y);
  MatZeroEntries(Y); // columns not owned by this rank must be 0 before the Allreduce-sum below
  Vec omega_col, y_col;
  int nsample_local = nsample / mpisize_samples;
  // Sanity check for parallel distribution:
  if (nsample % mpisize_samples != 0) {
    printf("ERROR: Number of threads for Hessian RandRangeFinder needs to be integer divisor of the numer of samples (%d)\n", nsample);
    exit(1);
  }
  
  for (int i_local= 0; i_local< nsample_local; i_local++) {
    int i_global = mpirank_samples * nsample_local + i_local;

    MatDenseGetColumnVecRead(Omega, i_global, &omega_col);
    MatDenseGetColumnVecWrite(Y, i_global, &y_col);

    // Apply matrix-vector product, if this sample belongs to this processor
    // if (mpirank_init ==0 && !quietmode) printf("%d Applying matrix-vector product %d / %d\n", mpirank_samples, i_global, nsample);
    MatMult(A, omega_col, y_col);

    MatDenseRestoreColumnVecRead(Omega, i_global, &omega_col);
    MatDenseRestoreColumnVecWrite(Y, i_global, &y_col);
  }
  // Allreduce the Columns
  int rows, cols;
  MatGetSize(Y, &rows, &cols);
  double* mytmp = new double[rows*cols];
  PetscScalar *ptr;
  MatDenseGetArray(Y, &ptr);
  for (int i=0; i<rows*cols; i++){
    mytmp[i] = ptr[i];
  }
  MPI_Allreduce(mytmp, ptr, rows*cols, MPI_DOUBLE, MPI_SUM, comm_samples);
  MatDenseRestoreArray(Y, &ptr);
  delete [] mytmp;

  
  /* Find orthonormal basis for Y */
  // Economy SVD of Y, keep ncut top left singular vectors
  SVDCreate(PETSC_COMM_WORLD, &svd); 
  SVDSetOperators(svd, Y, NULL); 
  SVDSetType(svd, SVDTRLANCZOS);  // or SVDCROSS, SVDLAPACK
  SVDSetDimensions(svd, ncut, 2*ncut, PETSC_DEFAULT); 
  SVDSetFromOptions(svd); 
  SVDSolve(svd); 
  SVDGetConverged(svd, &nconv); 
  if (nconv < ncut) {
    printf("ERROR: SVD converged to %D singular values, needed %D", nconv, ncut);
    exit(1);
  }
  // Extract Q = U[:,1:ncut] (left singular vectors)
  MatCreateDense(PETSC_COMM_WORLD, PETSC_DECIDE, PETSC_DECIDE, n, ncut, NULL, &Q); 
  Vec u_col;
  for (int i = 0; i < ncut; i++) {
    MatDenseGetColumnVecWrite(Q, i, &u_col);
    SVDGetSingularTriplet(svd, i, NULL, u_col, NULL);
    MatDenseRestoreColumnVecWrite(Q, i, &u_col);
  }
  
  /*  Compute Q^T * Omega and Q^T * Y */
  MatTransposeMatMult(Q, Omega, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &QtOmega); 
  MatTransposeMatMult(Q, Y, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &QtY);
  
  /* Solve least squares: B * (Q^T * Omega) = (Q^T * Y) */
  // Transpose: (Q^T*Omega)^T * B^T = (Q^T*Y)^T
  // Solve for B^T:  (Q^T*Omega)(Q^T*Omega)^T * B^T = (Q^T*Omega)(Q^T*Y)^T

  // Compute Gram = QtOmega * QtOmega^T
  Mat Gram;
  MatMatTransposeMult(QtOmega, QtOmega, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &Gram);
  // Compute RHS = QtOmega * QtY^T
  Mat RHS;
  MatMatTransposeMult(QtOmega, QtY, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &RHS);
  // Set up the solution matrix
  Mat X;
  MatDuplicate(Gram, MAT_DO_NOT_COPY_VALUES, &X);
  // Solve Gram * X = RHS for X (=B^T) using Petsc KSP solver
  KSP ksp;
  KSPCreate(PETSC_COMM_WORLD, &ksp);
  KSPSetOperators(ksp, Gram, Gram);
  // PC pc;
  // KSPGetPC(ksp, &pc);
  // PCSetType(pc, PCLU);
  KSPSetFromOptions(ksp);
  KSPMatSolve(ksp, RHS, X);

  KSPConvergedReason ksp_reason;
  KSPGetConvergedReason(ksp, &ksp_reason);
  if (ksp_reason < 0) {
    if (mpirank_world == 0) {
      printf("ERROR: Gram solve failed in HessianRandRangeFinder with KSP reason %d\n", (int)ksp_reason);
    }
    exit(1);
  }

  // Transpose X to get B
  MatTranspose(X, MAT_INITIAL_MATRIX, &B);

  // B should approximate the symmetric Rayleigh quotient Q'*A*Q (A assumed symmetric),
  // but the least-squares solve above only recovers B up to numerical noise, which can break
  // symmetry. Symmetrize explicitly so the eigensolver below is guaranteed real eigenpairs.
  Mat Bt, Bsym;
  MatTranspose(B, MAT_INITIAL_MATRIX, &Bt);
  MatDuplicate(B, MAT_COPY_VALUES, &Bsym);
  MatAXPY(Bsym, 1.0, Bt, SAME_NONZERO_PATTERN);
  MatScale(Bsym, 0.5);
  MatDestroy(&Bt);
  MatDestroy(&B);
  B = Bsym;

  /* Eigenvalue decomposition of B */
  EPSCreate(PETSC_COMM_WORLD, &eps);
  EPSSetOperators(eps, B, NULL);
  EPSSetProblemType(eps, EPS_HEP); // B is symmetrized above, use the Hermitian solver

  // Get ncut eigenvalues
  EPSSetDimensions(eps, ncut, PETSC_DEFAULT, PETSC_DEFAULT);  
  // EPSSetThreshold(EPS eps,PetscReal thres,PetscBool rel); // Alternatively, specify a threshold
  // OrderingL: get the largest real eigenvalues first
  EPSSetWhichEigenpairs(eps, EPS_LARGEST_REAL); 

  // Alternatively: Get all eigenvalues in a given interval [a,b]. This only works for the symmetric EPS solver! 
  // EPSSetWhichEigenpairs(eps, EPS_ALL); 
  // EPSSetInterval(eps, 0.0, 1e5);

  EPSSetFromOptions(eps);
  EPSSolve(eps);
  EPSGetConverged(eps, &nconv); 
  if (nconv < ncut) {
    printf("ERROR: EPS converged to %D eigenvalues, needed %D", nconv, ncut);
  }

  // Find number of positive eigenvalues
  int npos = ncut;
  if (use_positive_evals){
    PetscScalar ev;
    npos=0;
    for (int i = 0; i < ncut; i++) {
      EPSGetEigenpair(eps, i, &ev, NULL, NULL, NULL);
      if (ev > 1e-12) {
        npos++;
      }
    }
  }
  
  // Extract eigenvectors V and eigenvalues Lambda
  MatCreateDense(PETSC_COMM_WORLD, PETSC_DECIDE, PETSC_DECIDE, ncut, npos, NULL, &U); // This will be U from B = U*Lambda*V'
  PetscMalloc1(npos, &lambda);
  
  PetscScalar eigval;
  int id_pos = 0;
  for (int i = 0; i < ncut; i++) {
    EPSGetEigenpair(eps, i, &eigval, NULL, NULL, NULL);
    if (use_positive_evals) {
      if (eigval > 1e-12) {
        MatDenseGetColumnVecWrite(U, id_pos, &u_col);
        EPSGetEigenpair(eps, i, &eigval, NULL, u_col, NULL);
        lambda[id_pos] = eigval;  
        MatDenseRestoreColumnVecWrite(U, id_pos, &u_col);
        id_pos++;
      }
    } else {
      MatDenseGetColumnVecWrite(U, i, &u_col);
      EPSGetEigenpair(eps, i, &eigval, NULL, u_col, NULL);
      lambda[i] = eigval;  
      MatDenseRestoreColumnVecWrite(U, i, &u_col);
    }
  }
  // print the eigenvalues
  if (mpirank_world==0 && !quietmode) {
    printf("Dominant eigenvalues of the Hessian approximation:\n");
    printf("Use pos? %d, npos=%d\n", use_positive_evals, npos);
    for (int i = 0; i < npos; i++) {
      printf("%1.14e\n", lambda[i]);
    }
  }
  
  /* Project and store U_out = Q * U */
  MatMatMult(Q, U, MAT_INITIAL_MATRIX, PETSC_DEFAULT, U_out); 

  /* Store lambda*/
  MatCreateVecs(*U_out, lambda_out, NULL);
  PetscScalar *lambda_ptr;
  VecGetArrayWrite(*lambda_out, &lambda_ptr);
  for (int i = 0; i < npos; i++) {
    lambda_ptr[i] = lambda[i];
  }
  VecRestoreArrayWrite(*lambda_out, &lambda_ptr);

  // Cleanup
  PetscFree(lambda);
  MatDestroy(&Q);
  MatDestroy(&Y);
  MatDestroy(&QtOmega);
  MatDestroy(&Omega);
  MatDestroy(&QtY);
  MatDestroy(&Gram);
  MatDestroy(&RHS);
  MatDestroy(&X);
  MatDestroy(&B);
  MatDestroy(&U);
  SVDDestroy(&svd);
  EPSDestroy(&eps);
  KSPDestroy(&ksp);
  PetscRandomDestroy(&rctx);
}


void ComputeAdagB(const Mat A_re, const Mat A_im, const Mat B_re, const Mat B_im, Mat* AdagB_re, Mat* AdagB_im){

  Mat Out_re, Out_im;
  MatDuplicate(A_re, MAT_DO_NOT_COPY_VALUES, &Out_re);
  MatDuplicate(A_im, MAT_DO_NOT_COPY_VALUES, &Out_im);
  MatZeroEntries(Out_re);
  MatZeroEntries(Out_im);

  Mat tmp1, tmp2;
  //  Out_re = A_re^T*B_re + A_im^T*B_im 
  MatTransposeMatMult(A_re, B_re, MAT_INITIAL_MATRIX, PETSC_DETERMINE, &tmp1);
  MatTransposeMatMult(A_im, B_im, MAT_INITIAL_MATRIX, PETSC_DETERMINE, &tmp2);
  MatAXPY(Out_re, 1.0, tmp1, DIFFERENT_NONZERO_PATTERN); 
  MatAXPY(Out_re, 1.0, tmp2, DIFFERENT_NONZERO_PATTERN); 
  // => Out_im = -A_im^T*B_re + A_re^T*B_im
  MatTransposeMatMult(A_re, B_im, MAT_REUSE_MATRIX, PETSC_DETERMINE, &tmp1);
  MatTransposeMatMult(A_im, B_re, MAT_REUSE_MATRIX, PETSC_DETERMINE, &tmp2);
  MatAXPY(Out_im, 1.0, tmp1, DIFFERENT_NONZERO_PATTERN); 
  MatAXPY(Out_im, -1.0, tmp2, DIFFERENT_NONZERO_PATTERN); 
  MatDestroy(&tmp1);
  MatDestroy(&tmp2);

  *AdagB_re = Out_re;
  *AdagB_im = Out_im;
}


void ComputeTrace(const Mat A_re, const Mat A_im, double* trace_re, double* trace_im){
  
  int n;
  MatGetSize(A_re, &n, NULL);
  *trace_re = 0.0;
  *trace_im = 0.0;
  for (int i = 0; i < n; i++) {
    double a_re, a_im;
    MatGetValues(A_re, 1, &i, 1, &i, &a_re);
    MatGetValues(A_im, 1, &i, 1, &i, &a_im);
    *trace_re += a_re;
    *trace_im += a_im;
  }
}

Mat evalDenseMatFromMatshell(const Mat A_matshell){
  int nrows, ncols;
  MatGetSize(A_matshell, &nrows, &ncols);

  Mat A_dense;
  MatCreateSeqDense(PETSC_COMM_SELF, nrows, ncols, NULL, &A_dense);
  MatZeroEntries(A_dense);

  Vec e, Ae;
  VecCreateSeq(PETSC_COMM_SELF, ncols, &e);
  VecCreateSeq(PETSC_COMM_SELF, nrows, &Ae);

  for (int col = 0; col < ncols; ++col) {
    VecSet(e, 0.0);
    VecSetValue(e, col, 1.0, INSERT_VALUES);
    VecAssemblyBegin(e);
    VecAssemblyEnd(e);
    MatMult(A_matshell, e, Ae);
    for (int row = 0; row < nrows; ++row) {
      PetscScalar val;
      VecGetValues(Ae, 1, &row, &val);
      MatSetValue(A_dense, row, col, val, INSERT_VALUES);
    }
  }

  VecDestroy(&e);
  VecDestroy(&Ae);

  MatAssemblyBegin(A_dense, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(A_dense, MAT_FINAL_ASSEMBLY);

  return A_dense;
}