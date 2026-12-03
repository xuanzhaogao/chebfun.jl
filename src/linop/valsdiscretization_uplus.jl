"""
    uplus(A::ValsDiscretization)
    +A

Unary plus returns the original value discretization `A`.
"""
uplus(A::ValsDiscretization) = A
Base.:+(A::ValsDiscretization) = uplus(A)
