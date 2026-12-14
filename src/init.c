/*
 * init.c -- registration of the SIRAT native routines.
 */

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

SEXP C_scanFasta(SEXP, SEXP);
SEXP C_fastaHeaders(SEXP);
SEXP C_simBulk(SEXP);
SEXP C_atacBuild(SEXP);
SEXP C_simATAC(SEXP);
SEXP C_simCells(SEXP);
SEXP C_pcrCopies(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_bandSum(SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef callMethods[] =
{
	{"C_scanFasta", (DL_FUNC) &C_scanFasta, 2},
	{"C_fastaHeaders", (DL_FUNC) &C_fastaHeaders, 1},
	{"C_simBulk", (DL_FUNC) &C_simBulk, 1},
	{"C_atacBuild", (DL_FUNC) &C_atacBuild, 1},
	{"C_simATAC", (DL_FUNC) &C_simATAC, 1},
	{"C_simCells", (DL_FUNC) &C_simCells, 1},
	{"C_pcrCopies", (DL_FUNC) &C_pcrCopies, 6},
	{"C_bandSum", (DL_FUNC) &C_bandSum, 4},
	{NULL, NULL, 0}
};

void R_init_SIRAT(DllInfo *dll)
{
	R_registerRoutines(dll, NULL, callMethods, NULL, NULL);
	R_useDynamicSymbols(dll, FALSE);
	R_forceSymbols(dll, TRUE);
}
