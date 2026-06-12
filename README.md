# Simulação de Campo Magnético com Python

## 1. Campo Magnético de um Fio Retilíneo Infinito

Este código calcula e visualiza o campo magnético gerado por um fio
retilíneo infinito utilizando a expressão analítica:

\[ B = `\frac{\mu_0 I}{2\pi R}`{=tex} \]

### Código

``` python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

mu0 = 4 * np.pi * 1e-7
I = 2.0

x = np.linspace(-2, 2, 300)
y = np.linspace(-2, 2, 300)
X, Y = np.meshgrid(x, y)

R = np.sqrt(X**2 + Y**2)
R[R < 0.05] = np.nan

Bx = -(mu0 * I / (2 * np.pi)) * Y / (R**2)
By = (mu0 * I / (2 * np.pi)) * X / (R**2)

B = np.sqrt(Bx**2 + By**2)

plt.figure(figsize=(10, 8))

plt.contourf(X, Y, B, levels=50, cmap='plasma',
             norm=LogNorm(), alpha=0.7)

lw = 4 * B / np.nanmax(B)

stream = plt.streamplot(
    X, Y, Bx, By,
    color=B,
    cmap='viridis',
    norm=LogNorm(),
    density=2.5,
    linewidth=lw,
    arrowsize=1.2
)

plt.scatter(0, 0, s=250, color='black',
            edgecolors='white',
            linewidths=1.5,
            zorder=10,
            label='Fio')

cbar = plt.colorbar(stream.lines)
cbar.set_label('|B| (T)')

plt.xlabel('x (m)')
plt.ylabel('y (m)')
plt.title('Campo Magnético de um Fio Retilíneo Infinito')

plt.grid(alpha=0.2)
plt.axis('equal')
plt.legend()

plt.tight_layout()
plt.savefig('campo_magnetico_fio.png', dpi=600,
            bbox_inches='tight')
plt.show()
```

------------------------------------------------------------------------

## 2. Campo Magnético de um Fio Curvo

Este código utiliza a Lei de Biot--Savart para calcular numericamente o
campo magnético produzido por um fio curvo discretizado.

\[
d`\vec{B}`{=tex}=`\frac{\mu_0 I}{4\pi}`{=tex}`\frac{d\vec{l}\times\vec{r}}{r^3}`{=tex}
\]

### Código

``` python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

mu0 = 4 * np.pi * 1e-7
I = 2.0

x = np.linspace(-2, 2, 250)
y = np.linspace(-2, 2, 250)

X, Y = np.meshgrid(x, y)

Bx = np.zeros_like(X)
By = np.zeros_like(Y)

R_fio = 1.0
theta = np.linspace(0, np.pi, 300)

xf = R_fio * np.cos(theta)
yf = R_fio * np.sin(theta)

dx = np.gradient(xf)
dy = np.gradient(yf)

for i in range(len(theta)):

    x0 = xf[i]
    y0 = yf[i]

    dlx = dx[i]
    dly = dy[i]

    Rx = X - x0
    Ry = Y - y0

    R = np.sqrt(Rx**2 + Ry**2)
    R[R < 0.03] = np.nan

    dBz = (mu0 * I / (4 * np.pi)) * (
        dlx * Ry - dly * Rx
    ) / (R**3)

    Bx += -dBz * Ry / R
    By += dBz * Rx / R

B = np.sqrt(Bx**2 + By**2)

plt.figure(figsize=(10, 8))

plt.contourf(X, Y, B, levels=50,
             cmap='plasma',
             norm=LogNorm(),
             alpha=0.7)

lw = 4 * B / np.nanmax(B)

stream = plt.streamplot(
    X, Y, Bx, By,
    color=B,
    cmap='viridis',
    norm=LogNorm(),
    density=2.0,
    linewidth=lw,
    arrowsize=1.2
)

plt.plot(xf, yf, color='black',
         linewidth=4,
         label='Fio semicircular')

cbar = plt.colorbar(stream.lines)
cbar.set_label('|B| (T)')

plt.xlabel('x (m)')
plt.ylabel('y (m)')
plt.title('Campo Magnético Gerado por um Fio Curvo')

plt.axis('equal')
plt.grid(alpha=0.2)
plt.legend()

plt.tight_layout()

plt.savefig('campo_magnetico_fio_curvo.png',
            dpi=600,
            bbox_inches='tight')

plt.show()
```
