# Transient Analysis of Two-Dimensional Problems  
**Finite Element Method (FEM) Project**  
**Authors:** Prathamesh Varma, Madhu  
**Guide:** Prof. Raghu Piska  

---

## 📌 Project Overview

This project implements the **transient analysis of 2D problems** using the **Finite Element Method (FEM)**.  
The goal is to numerically compute the time-dependent response of a cantilever domain using:

- **Constant Average Acceleration (Newmark-β method)**
- **Linear Acceleration Scheme**

The numerical solution is compared against the reference textbook solution for the cantilever tip response.

---

## 🧩 Problem Description

The governing PDE for the transient field variable \(u(x, y, t)\) is:

\[
c_1 \frac{\partial u}{\partial t}
+ c_2 \frac{\partial^2 u}{\partial t^2}
- \frac{\partial}{\partial x}\left( a_{11} \frac{\partial u}{\partial x} \right)
- \frac{\partial}{\partial y}\left( a_{22} \frac{\partial u}{\partial y} \right)
= f(x, y, t)
\]

The physical domain is a **cantilever beam**.  
Material density is \( \rho = 15.2 \text{ slugs/ft}^3 \).  
Initial displacement and velocity are zero.

---

## 🧮 FEM Formulation

### 1. **Spatial Discretization**
The domain is meshed using **bilinear quadrilateral elements**.

The approximate field is:
\[
u(x,y,t) = \sum_{j=1}^n u_j(t) \Psi_j(x,y)
\]

### 2. **Jacobian and Shape Functions**

The element stiffness matrix is:

\[
K^e_{ij} = 
\int_{-1}^{1} \int_{-1}^{1}
\left[
a_{11}
\left(
J^\*_{11} \Psi_{i,\xi} + J^\*_{12} \Psi_{i,\eta}
\right)
\left(
J^\*_{11} \Psi_{j,\xi} + J^\*_{12} \Psi_{j,\eta}
\right)
+
a_{22}
\left(
J^\*_{21} \Psi_{i,\xi} + J^\*_{22} \Psi_{i,\eta}
\right)
\left(
J^\*_{21} \Psi_{j,\xi} + J^\*_{22} \Psi_{j,\eta}
\right)
\right] |J| \, d\xi d\eta
\]

Mass matrix:

\[
M^e_{ij}
= \int_{-1}^1 \int_{-1}^1 c\, \Psi_i \Psi_j |J| d\xi d\eta
\]

Both integrals are evaluated using **2-point Gauss Quadrature**.
