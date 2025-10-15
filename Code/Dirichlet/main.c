#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include <time.h> 
#include <mpi.h>


int Nx = 100;
int Ny = 100;
double Lx = 1, Ly = 1;
double D = 1;
int cas = 2;

void charge_c(int me, int n, int np, int* ibeg, int* iend) //repartition de la charge
{
    int r = n % np;
    if (me < r) {
        *ibeg = (me) * (n / np + 1);
        *iend = (me + 1) * (n / np + 1) - 1;
    }
    else {
        *ibeg = r + me * (n / np);
        *iend = *ibeg + n / np - 1;
    }
}


double* produit(double alpha, double beta, double gamma, double* x, int l, int m) {  //fonction qui permet de faire le produit par la matrice du probleme

    int n = l * m;
    double* prod;
    prod = (double*)malloc((n) * sizeof(double));



    for (int i = 0; i < l; i++) {
        if (i == 0) {
            prod[i] = alpha * x[i] + beta * x[i + 1] + gamma * x[i + l];
        }
        else if (i == l - 1) {
            prod[i] = beta * x[i - 1] + alpha * x[i] + gamma * x[i + l];
        }
        else {
            prod[i] = beta * x[i - 1] + alpha * x[i] + beta * x[i + 1] + gamma * x[i + l];
        }
    }

    for (int i = l; i < n - l; i++) {
        if (i % l == 0) {
            prod[i] = gamma * x[i - l] + alpha * x[i] + beta * x[i + 1] + gamma * x[i + l];
        }
        else if (i % l == l - 1) {
            prod[i] = gamma * x[i - l] + beta * x[i - 1] + alpha * x[i] + gamma * x[i + l];
        }
        else {
            prod[i] = gamma * x[i - l] + beta * x[i - 1] + alpha * x[i] + beta * x[i + 1] + gamma * x[i + l];
        }
    }

    for (int i = n - l; i < n; i++) {
        if (i == n - l) {
            prod[i] = gamma * x[i - l] + alpha * x[i] + beta * x[i + 1];
        }
        else if (i == n - 1) {
            prod[i] = gamma * x[i - l] + beta * x[i - 1] + alpha * x[i];
        }
        else {
            prod[i] = gamma * x[i - l] + beta * x[i - 1] + alpha * x[i] + beta * x[i + 1];
        }
    }

    return prod;
}






double* Sousvect(double* x, double* y, int n)
{
    double* s;
    s = (double*)malloc(n * sizeof(double));
    for (int i = 0;i < n;i++) {
        s[i] = x[i] - y[i];
    }
    return s;
}


double* Sommevect(double* x, double* y, int n)
{
    double* s;
    s = (double*)malloc(n * sizeof(double));
    for (int i = 0;i < n;i++) {
        s[i] = x[i] + y[i];
    }
    return s;
}



double produit_scalaire(double* X, double* Y, int N)
{
    double s;
    s = 0;
    for (int i = 0;i < N;i++)
    {
        s = s + X[i] * Y[i];


    }
    return s;
}



double* multi_scalaire(double a, double* x, int n)
{
    double* h;
    h = (double*)malloc(n * sizeof(double));
    for (int i = 0;i < n;i++)
    {
        h[i] = a * x[i];
    }
    return h;
}


double f(double x, double y, double t, int cas)
{
    if (cas == 1) {
        return 2 * (y - pow(y, 2) + x - pow(x, 2));
    }

    else if (cas == 2) {
        return sin(x) + cos(y);
    }

    else if (cas == 3) {
        double pi = 4 * atan(1.);
        return exp(-(x - Lx / 2) * (x - Lx / 2)) * exp(-(y - Ly / 2) * (y - Ly / 2)) * cos((pi * t) / 2);
    }
}

double g(double x, double y, double t, int cas)
{
    if (cas == 1) {
        return 0;
    }

    else if (cas == 2) {
        return sin(x) + cos(y);
    }

    else if (cas == 3) {
        return 0;
    }
}


double h(double x, double y, double t, int cas)
{
    if (cas == 1) {
        return 0;
    }

    else if (cas == 2) {

        return sin(x) + cos(y);
    }

    else if (cas == 3) {
        return 1;
    }
}








double* Source2(double dt, double t, double* u, int cas, int ibeg, int iend, int nproc, int rank, int r, double* g1, double* g2) {  //terme source
    double dx = Lx / (Nx + 1);
    double dy = Ly / (Ny + 1);
    int i, j, I, N;
    if (rank == 0)
    {
        N = iend + r - ibeg + 1;
    }

    else if (rank == nproc - 1)
    {
        N = iend + r - ibeg + 1;
    }

    else
    {
        N = iend - ibeg + 2 * r + 1;
    }
    double* b = (double*)malloc(Nx * N * sizeof(double));

    if (rank == 0) {
        for (j = 1; j <= iend + r + 1; ++j) {
            if (j == 1) {
                for (i = 1; i <= Nx; ++i) {
                    I = (j - 1) * Nx + i - 1;
                    b[I] = u[I] + dt * (f(i * dx, j * dy, t, cas) + D / (dy * dy) * g(i * dx, 0, t, cas));
                    if (i == 1)
                        b[I] += dt * (D / (dx * dx) * h(0, j * dy, t, cas));
                    if (i == Nx)
                        b[I] += dt * (D / (dx * dx) * h(dx * (Nx + 1), j * dy, t, cas));
                }
            }
            else if (j >= 2 && j < iend + r + 1) {
                for (i = 1; i <= Nx; ++i) {
                    I = (j - 1) * Nx + i - 1;
                    b[I] = u[I] + dt * f(i * dx, j * dy, t, cas);
                    if (i == 1)
                        b[I] += dt * (D / (dx * dx) * h(0, j * dy, t, cas));
                    if (i == Nx)
                        b[I] += dt * (D / (dx * dx) * h(dx * (Nx + 1), j * dy, t, cas));
                }
            }
            else if (j == iend + r + 1) {
                for (i = 1; i <= Nx; ++i) {
                    I = (j - 1) * Nx + i - 1;
                    b[I] = u[I] + dt * (f(i * dx, j * dy, t, cas) + D / (dy * dy) * g2[i - 1]);
                    if (i == 1)
                        b[I] += dt * (D / (dx * dx) * h(0, j * dy, t, cas));
                    if (i == Nx)
                        b[I] += dt * (D / (dx * dx) * h(dx * (Nx + 1), j * dy, t, cas));
                }
            }
        }
    }
    else if (rank == nproc - 1) {
        for (j = ibeg - r + 1; j <= iend + 1; ++j) {
            if (j == ibeg - r + 1) {
                for (i = 1; i <= Nx; ++i) {
                    I = (j - ibeg + r - 1) * Nx + i - 1;
                    b[I] = u[I] + dt * (f(i * dx, j * dy, t, cas) + D / (dy * dy) * g1[i - 1]);
                    if (i == 1)
                        b[I] += dt * (D / (dx * dx) * h(0, j * dy, t, cas));
                    if (i == Nx)
                        b[I] += dt * (D / (dx * dx) * h(dx * (Nx + 1), j * dy, t, cas));
                }
            }
            else if (j >= ibeg - r + 2 && j < iend + 1) {
                for (i = 1; i <= Nx; ++i) {
                    I = (j - ibeg + r - 1) * Nx + i - 1;
                    b[I] = u[I] + dt * f(i * dx, j * dy, t, cas);
                    if (i == 1)
                        b[I] += dt * (D / (dx * dx) * h(0, j * dy, t, cas));
                    if (i == Nx)
                        b[I] += dt * (D / (dx * dx) * h(dx * (Nx + 1), j * dy, t, cas));
                }
            }
            else if (j == iend + 1) {
                for (i = 1; i <= Nx; ++i) {
                    I = (j - ibeg + r - 1) * Nx + i - 1;
                    b[I] = u[I] + dt * (f(i * dx, j * dy, t, cas) + D / (dy * dy) * g(i * dx, (Ny + 1) * dy, t, cas));
                    if (i == 1)
                        b[I] += dt * (D / (dx * dx) * h(0, j * dy, t, cas));
                    if (i == Nx)
                        b[I] += dt * (D / (dx * dx) * h(dx * (Nx + 1), j * dy, t, cas));
                }
            }
        }
    }
    else {
        for (j = ibeg - r + 1; j <= iend + r + 1; ++j) {
            if (j == ibeg - r + 1) {
                for (i = 1; i <= Nx; ++i) {
                    I = (j - ibeg + r - 1) * Nx + i - 1;
                    b[I] = u[I] + dt * (f(i * dx, j * dy, t, cas) + D / (dy * dy) * g1[i - 1]);
                    if (i == 1)
                        b[I] += dt * (D / (dx * dx) * h(0, j * dy, t, cas));
                    if (i == Nx)
                        b[I] += dt * (D / (dx * dx) * h(dx * (Nx + 1), j * dy, t, cas));
                }
            }
            else if (j >= ibeg - r + 2 && j < iend + r + 1) {
                for (i = 1; i <= Nx; ++i) {
                    I = (j - ibeg + r - 1) * Nx + i - 1;
                    b[I] = u[I] + dt * f(i * dx, j * dy, t, cas);
                    if (i == 1)
                        b[I] += dt * (D / (dx * dx) * h(0, j * dy, t, cas));
                    if (i == Nx)
                        b[I] += dt * (D / (dx * dx) * h(dx * (Nx + 1), j * dy, t, cas));
                }
            }
            else if (j == iend + r + 1) {
                for (i = 1; i <= Nx; ++i) {
                    I = (j - ibeg + r - 1) * Nx + i - 1;
                    b[I] = u[I] + dt * (f(i * dx, j * dy, t, cas) + D / (dy * dy) * g2[i - 1]);
                    if (i == 1)
                        b[I] += dt * (D / (dx * dx) * h(0, j * dy, t, cas));
                    if (i == Nx)
                        b[I] += dt * (D / (dx * dx) * h(dx * (Nx + 1), j * dy, t, cas));
                }
            }
        }
    }
    return b;
}
double* gradc(double alpha, double beta, double gamma, double* source, double eps, int kmax, int l, int m) //gradient conjugué
{
    double* x, * r, * z, * p, * r0;
    double a, re, b, y;
    int k, n = l * m;
    r = (double*)malloc((n) * sizeof(double));
    z = (double*)malloc((n) * sizeof(double));
    p = (double*)malloc((n) * sizeof(double));
    r0 = (double*)malloc((n) * sizeof(double));
    x = (double*)malloc((n) * sizeof(double));

    for (int i = 0; i < n; i++)
    {
        x[i] = 0;
    }

    r = Sousvect(source, produit(alpha, beta, gamma, x, l, m), n);
    p = r;
    re = sqrt(produit_scalaire(r, r, n));
    k = 0;

    while (k < kmax && re > eps)
    {
        re = sqrt(produit_scalaire(r, r, n));
        z = produit(alpha, beta, gamma, p, l, m);
        a = produit_scalaire(r, r, n) / produit_scalaire(z, p, n);

        x = Sommevect(x, multi_scalaire(a, p, n), n);
        r0 = r;
        r = Sousvect(r0, multi_scalaire(a, z, n), n);
        b = produit_scalaire(r, r, n) / produit_scalaire(r0, r0, n);
        p = Sommevect(r, multi_scalaire(b, p, n), n);
        k = k + 1;
    }
    return x;
}




double L2(double* u, double* g, int Nx, int l) // erreur entre la solution et la solution communique par le proc suivant (ou precedent) au milieu du recouvrement  
{
    double err = 0;
    double s;
    for (int i = 1;i <= Nx;i++)
    {
        int I = l * Nx + (i - 1);
        err = err + pow(u[I] - g[i - 1], 2);
    }
    return err;
}



int main(int argc, char* argv[])
{
    int kmax = 10000, rank, ibeg, iend, nproc, N, n = Nx * Ny, r = 2, nb_shwartz = 100, s, I, l, m;
    double* w, * z, * u, * g1, * g2, * vecteur_shwarz;
    double alpha, beta, gamma, tf = 4, tn, nb_1 = 10, pi = 3.14, epsilon = 0.0000001;
    double dx, dy, dt;
    dx = Lx / (Nx + 1);
    dy = Ly / (Ny + 1);
    dt = tf / nb_1;
    alpha = 1 + dt * D * ((2 / (pow(dx, 2)) + 2 / pow(dy, 2)));
    beta = (-1 / pow(dx, 2)) * D * dt;
    gamma = (-1 / pow(dy, 2)) * D * dt;










    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);
    charge_c(rank, Ny, nproc, &ibeg, &iend);

    double start_time, end_time, total_time;
    start_time = MPI_Wtime();

    if (rank == 0)
    {
        N = iend + r - ibeg + 1;
    }

    else if (rank == nproc - 1)
    {
        N = iend + r - ibeg + 1;
    }

    else
    {
        N = iend - ibeg + 2 * r + 1;
    }


    u = (double*)calloc(Nx * (N), sizeof(double));


    z = (double*)malloc(Nx * (N) * sizeof(double));

    w = (double*)malloc(Nx * (N) * sizeof(double));




    double erreur;
    double swhartz = 1;
    int iter = 0;

    g1 = (double*)calloc(Nx, sizeof(double));
    g2 = (double*)calloc(Nx, sizeof(double));



    vecteur_shwarz = (double*)calloc(Nx, sizeof(double));


    for (int ni = 0;ni < nb_1;ni++)
    {
        tn = (ni + 1) * dt;
        while (sqrt(swhartz) > 1e-6 && iter < nb_shwartz)
        {
            z = Source2(dt, tn, u, cas, ibeg, iend, nproc, rank, r, g1, g2);

            w = gradc(alpha, beta, gamma, z, epsilon, kmax, Nx, N);

            u = w;

            if (rank != 0)
            {
                MPI_Send(&u[(2 * r) * Nx], Nx, MPI_DOUBLE, rank - 1, 0, MPI_COMM_WORLD);
                MPI_Send(&u[(2 * r - 1) * Nx], Nx, MPI_DOUBLE, rank - 1, 1, MPI_COMM_WORLD);
                MPI_Recv(g1, Nx, MPI_DOUBLE, rank - 1, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                MPI_Recv(vecteur_shwarz, Nx, MPI_DOUBLE, rank - 1, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                s = 0;
                for (int i = 1;i <= Nx;i++)
                {

                    s = s + pow(u[i - 1] - vecteur_shwarz[i - 1], 2);
                }
                //     erreur=s;

                erreur = L2(u, vecteur_shwarz, Nx, 0);

            }
            if (rank != nproc - 1)
            {
                if (rank == 0) {

                    MPI_Send(&u[(iend - r) * Nx], Nx, MPI_DOUBLE, rank + 1, 0, MPI_COMM_WORLD);
                    MPI_Send(&u[(iend - r + 1) * Nx], Nx, MPI_DOUBLE, rank + 1, 1, MPI_COMM_WORLD);
                    MPI_Recv(g2, Nx, MPI_DOUBLE, rank + 1, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    MPI_Recv(vecteur_shwarz, Nx, MPI_DOUBLE, rank + 1, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

                    s = 0;
                    for (int i = 1;i <= Nx;i++)
                    {
                        I = (iend - ibeg + r) * Nx + (i - 1);
                        s = s + pow(u[I] - vecteur_shwarz[i - 1], 2);
                    }
                    //erreur=s;

                    erreur = L2(u, vecteur_shwarz, Nx, iend - ibeg + r);




                }
                else {

                    MPI_Send(&u[(iend - ibeg) * Nx], Nx, MPI_DOUBLE, rank + 1, 0, MPI_COMM_WORLD);
                    MPI_Send(&u[(iend - ibeg + 1) * Nx], Nx, MPI_DOUBLE, rank + 1, 1, MPI_COMM_WORLD);
                    MPI_Recv(g2, Nx, MPI_DOUBLE, rank + 1, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    MPI_Recv(vecteur_shwarz, Nx, MPI_DOUBLE, rank + 1, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

                    s = 0;
                    for (int i = 1;i <= Nx;i++)
                    {
                        I = (iend - ibeg + 2 * r) * Nx + (i - 1);
                        s = s + pow(u[I] - vecteur_shwarz[i - 1], 2);
                    }
                    //erreur=s;

                    erreur = L2(u, vecteur_shwarz, Nx, iend - ibeg + 2 * r);

                }
            }
            MPI_Allreduce(&erreur, &swhartz, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

            iter = iter + 1;
        }

        if (rank == 0)
        {
            l = ibeg;
            m = iend + r;
        }

        else if (rank == nproc - 1)
        {
            l = ibeg - r;
            m = iend;
        }

        else
        {
            l = ibeg - r;
            m = iend + r;
        }



        FILE* fichier;
        char file_name[256];
        sprintf(file_name, "sol.%d.%d.txt", rank, ni);
        fichier = fopen(file_name, "w");
        for (int i = 1; i <= Nx; i++)
        {
            for (int j = l + 1;j < m + 1;j++)
            {
                int I = (j - l - 1) * Nx + i - 1;
                fprintf(fichier, "%f %f %f \n", i * dx, j * dy, u[I]);
            }
        }
        fclose(fichier);




    }
    end_time = MPI_Wtime(); // Enregistrer le temps de fin

    total_time = end_time - start_time; // Calculer le temps total de calcul

    printf("Processus %d - Temps de calcul : %f secondes\n", rank, total_time);


    MPI_Finalize();



    return 0;
}

