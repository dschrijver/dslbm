#ifndef DEFINITIONS_H
#define DEFINITIONS_H

// ---------------------------
//          Stencil
// ---------------------------
// #define D2Q9
#define D3Q27

// ---------------------------
//     Boundary conditions
// ---------------------------
#define XPERIODIC
// #define YPERIODIC
#define ZPERIODIC

// #define LEFT_NOSLIP
// #define RIGHT_NOSLIP
#define BOTTOM_NOSLIP
#define TOP_NOSLIP
// #define BACK_NOSLIP
// #define FRONT_NOSLIP

// #define LEFT_THETA 90.0
// #define RIGHT_THETA 90.0
#define BOTTOM_THETA 90.0
#define TOP_THETA 90.0
// #define BACK_THETA 90.0
// #define FRONT_THETA 90.0

// --------------------------
//     Initial conditions
// --------------------------
#define INI_FLUID_1 // Stationary fluid, only RED component

#endif
